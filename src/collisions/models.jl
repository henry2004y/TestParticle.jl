# Continuous plasma (EM-BAOAB / Coulomb) and neutral-gas MCC collision models.

"""
    AbstractCollisionModel

Abstract supertype for `isbits`-friendly background-medium collision operators.
"""
abstract type AbstractCollisionModel end

"""
    NoCollision()

Zero-overhead collision model representing a collisionless background.
"""
struct NoCollision <: AbstractCollisionModel end

@inline function _apply_collision(v, r, t, dt, p, ::NoCollision, rng::_ParticleRNG)
    return v, rng, Int32(0)
end

"""
    CompositeCollision(models...)

Combine multiple [`AbstractCollisionModel`](@ref) instances sequentially within each
splitting step. Nested `CompositeCollision`s are flattened and [`NoCollision`](@ref) entries
are dropped automatically.
"""
struct CompositeCollision{C <: Tuple} <: AbstractCollisionModel
    models::C
end

@inline _flatten_collisions() = ()
@inline _flatten_collisions(::NoCollision, rest...) = _flatten_collisions(rest...)
@inline _flatten_collisions(c::CompositeCollision, rest...) =
    (_flatten_collisions(c.models...)..., _flatten_collisions(rest...)...)
@inline _flatten_collisions(c::AbstractCollisionModel, rest...) =
    (c, _flatten_collisions(rest...)...)

function CompositeCollision(models::AbstractCollisionModel...)
    flat = _flatten_collisions(models...)
    isempty(flat) && return NoCollision()
    length(flat) == 1 && return first(flat)
    return CompositeCollision{typeof(flat)}(flat)
end

function Adapt.adapt_structure(to, c::CompositeCollision)
    return CompositeCollision(map(m -> Adapt.adapt(to, m), c.models))
end

@inline _apply_composite(::Tuple{}, v, r, t, dt, p, rng::_ParticleRNG, ncoll::Int32) =
    (v, rng, ncoll)
@inline function _apply_composite(
        models::Tuple{M, Vararg}, v, r, t, dt, p, rng::_ParticleRNG, ncoll::Int32
    ) where {M}
    v1, rng1, c1 = _apply_collision(v, r, t, dt, p, models[1], rng)
    return _apply_composite(Base.tail(models), v1, r, t, dt, p, rng1, ncoll + c1)
end

@inline function _apply_collision(
        v, r, t, dt, p, c::CompositeCollision, rng::_ParticleRNG
    )
    return _apply_composite(c.models, v, r, t, dt, p, rng, Int32(0))
end

@inline function _particle_mass(p, ::Type{T}) where {T}
    hasproperty(p, :m) || throw(
        ArgumentError("Collision models require parameter field `m` (particle mass).")
    )
    return T(p.m)
end

@inline _particle_charge(p, m::T) where {T} = T(p.q2m) * m

# --- Part A: Continuous Plasma Collisions ---

"""
    LangevinCollision(ν, T; u = ZeroField(), kB = KB_SI)
    LangevinCollision(; ν, T, u = ZeroField(), kB = KB_SI)
    LangevinCollision(ν, bg::BackgroundPlasma)

Constant- or spatially varying-rate Ornstein–Uhlenbeck / Langevin collision operator with
collision frequency `ν` [s⁻¹], target temperature `T` [K], and bulk drift `u` [m/s].

Under EM-BAOAB operator splitting, the velocity update in `v - u` is solved analytically:
`v′ = u + e^{-ν Δt}(v - u) + √((kB T / m)(1 - e^{-2 ν Δt})) ξ`, preserving the exact
Maxwellian equilibrium temperature `T` at any finite time step `Δt`.
"""
struct LangevinCollision{N, T, U, K <: Real} <: AbstractCollisionModel
    ν::N
    T::T
    u::U
    kB::K
end

function LangevinCollision(ν, T; u = ZeroField(), kB::Real = KB_SI)
    ν_f = _prepare_scalar_field(ν)
    T_f = _prepare_scalar_field(T)
    u_f = _prepare_vec_field(u)
    ν_f isa Real && ν_f < 0 &&
        throw(ArgumentError("Langevin collision rate `ν` must be non-negative; got $ν_f."))
    T_f isa Real && T_f < 0 &&
        throw(ArgumentError("Langevin temperature `T` must be non-negative; got $T_f."))
    kB > 0 || throw(ArgumentError("Boltzmann constant `kB` must be positive; got $kB."))
    kf = float(kB)
    return LangevinCollision{typeof(ν_f), typeof(T_f), typeof(u_f), typeof(kf)}(
        ν_f, T_f, u_f, kf
    )
end

function LangevinCollision(; ν, T, u = ZeroField(), kB::Real = KB_SI)
    return LangevinCollision(ν, T; u, kB)
end

function LangevinCollision(ν, bg::BackgroundPlasma)
    return LangevinCollision(ν, bg.T; u = bg.u, kB = bg.kB)
end

function Adapt.adapt_structure(to, c::LangevinCollision)
    return LangevinCollision(
        Adapt.adapt(to, c.ν),
        Adapt.adapt(to, c.T),
        Adapt.adapt(to, c.u),
        c.kB
    )
end

@inline function _apply_collision(
        v::SVector{3, T}, r, t, dt, p, c::LangevinCollision, rng::_ParticleRNG
    ) where {T}
    ν_loc = T(_eval_scalar(c.ν, r, t))
    ν_loc <= zero(T) && return v, rng, Int32(0)
    T_loc = max(zero(T), T(_eval_scalar(c.T, r, t)))
    u_loc = SVector{3, T}(_eval_vec(c.u, r, t))
    m = _particle_mass(p, T)
    x = ν_loc * T(dt)
    c1 = exp(-x)
    σ = sqrt(((T(c.kB) / m) * T_loc) * max(zero(T), -expm1(-T(2) * x)))
    ξ, rng_next = _randn3(T, rng)
    v_new = u_loc + c1 * (v - u_loc) + σ * ξ
    return v_new, rng_next, Int32(0)
end

"""
    CoulombCollision(background::BackgroundPlasma; substep_tol = 0.05, max_substeps = 64)

Velocity-dependent Spitzer–Chandrasekhar Fokker–Planck Coulomb collision operator against a
Maxwellian [`BackgroundPlasma`](@ref). Dynamically substeps within each splitting interval
so `max(ν_s, C_⊥/w²) Δt_sub <= substep_tol`, up to `max_substeps`.
"""
struct CoulombCollision{BG <: BackgroundPlasma, S <: AbstractFloat} <: AbstractCollisionModel
    background::BG
    substep_tol::S
    max_substeps::Int32
end

function CoulombCollision(
        bg::BackgroundPlasma; substep_tol::Real = 0.05, max_substeps::Integer = 64
    )
    substep_tol > 0 ||
        throw(ArgumentError("`substep_tol` must be positive; got $substep_tol."))
    max_substeps >= 1 ||
        throw(ArgumentError("`max_substeps` must be >= 1; got $max_substeps."))
    tol = float(substep_tol)
    return CoulombCollision{typeof(bg), typeof(tol)}(bg, tol, Int32(max_substeps))
end

function Adapt.adapt_structure(to, c::CoulombCollision)
    return CoulombCollision(Adapt.adapt(to, c.background), c.substep_tol, c.max_substeps)
end

@inline function _coulomb_gamma(
        q2m::T, qb::T, eps0::T, n_b::T, lnΛ::T
    ) where {T <: AbstractFloat}
    # Form ratios before squaring so SI Float32 charge/mass/permittivity products cannot underflow.
    r = q2m * (qb / eps0)
    return (r * r) * (n_b * lnΛ / (T(4) * T(π)))
end

@inline function _coulomb_substep_coeffs(
        wmag::T, Γ::T, mass_ratio::T, vth::T, T_b::T
    ) where {T <: AbstractFloat}
    if T_b <= zero(T)
        if wmag <= zero(T)
            return zero(T), zero(T), zero(T)
        end
        Γ_over_w = Γ / wmag
        ν_s = (one(T) + mass_ratio) * ((Γ_over_w / wmag) / wmag)
        # Cold background has zero parallel diffusion and pure pitch-angle scattering C_⊥1 = Γ / w.
        return ν_s, zero(T), Γ_over_w
    end
    x = wmag / vth
    G_over_x, erf_m_G_over_x = _chandrasekhar_coeffs(x)
    Γ_over_vth = Γ / vth
    two_Γ_over_vth = T(2) * Γ_over_vth
    ν_s = (one(T) + mass_ratio) * ((two_Γ_over_vth / vth) / vth) * G_over_x
    C_par = two_Γ_over_vth * G_over_x
    C_perp1 = Γ_over_vth * erf_m_G_over_x
    return ν_s, C_par, C_perp1
end

"""
    coulomb_rates(v, q, m, bg::BackgroundPlasma; r = SA[0.0, 0.0, 0.0], t = 0.0)
    coulomb_rates(v, p, bg::BackgroundPlasma; r = SA[0.0, 0.0, 0.0], t = 0.0)

Return local Spitzer–Chandrasekhar Coulomb collision frequencies and diffusion coefficients
`(; ν_s, ν_par, ν_perp, D_par, D_perp)` [s⁻¹, m²/s³] for a test particle of velocity `v`,
charge `q`, and mass `m` colliding with [`BackgroundPlasma`](@ref) `bg` at `(r, t)`.
"""
function coulomb_rates(
        v, q::Real, m::Real, bg::BackgroundPlasma;
        r = SA[0.0, 0.0, 0.0], t::Real = 0.0
    )
    T = float(promote_type(eltype(v), typeof(q), typeof(m), typeof(bg.q), typeof(bg.m)))
    r_T = SVector{3, T}(r[1], r[2], r[3])
    v_T = SVector{3, T}(v[1], v[2], v[3])
    n_b = T(_eval_scalar(bg.n, r_T, t))
    if n_b <= zero(T)
        z = zero(T)
        return (; ν_s = z, ν_par = z, ν_perp = z, D_par = z, D_perp = z)
    end
    T_b = max(zero(T), T(_eval_scalar(bg.T, r_T, t)))
    u_b = SVector{3, T}(_eval_vec(bg.u, r_T, t))
    lnΛ = T(_eval_scalar(bg.coulomb_log, r_T, t))
    w = v_T - u_b
    wmag = hypot(w[1], w[2], w[3])
    q_T = T(q)
    qb_T = T(bg.q)
    m_T = T(m)
    mb_T = T(bg.m)
    eps0_T = T(bg.eps0)
    Γ = _coulomb_gamma(q_T / m_T, qb_T, eps0_T, n_b, lnΛ)
    vth = T_b > zero(T) ? sqrt(T(2) * (T(bg.kB) / mb_T) * T_b) : zero(T)
    ν_s, C_par, C_perp1 = _coulomb_substep_coeffs(wmag, Γ, m_T / mb_T, vth, T_b)
    D_par = T(0.5) * C_par
    D_perp = T(0.5) * C_perp1
    if wmag > zero(T)
        ν_par = (C_par / wmag) / wmag
        ν_perp = ((T(2) * C_perp1) / wmag) / wmag
    else
        ν_par = C_par > zero(T) ? T(Inf) : zero(T)
        ν_perp = C_perp1 > zero(T) ? T(Inf) : zero(T)
    end
    return (; ν_s, ν_par, ν_perp, D_par, D_perp)
end

function coulomb_rates(
        v, p, bg::BackgroundPlasma; r = SA[0.0, 0.0, 0.0], t::Real = 0.0
    )
    T = float(promote_type(eltype(v), typeof(p.q2m)))
    m = _particle_mass(p, T)
    q = _particle_charge(p, m)
    return coulomb_rates(v, q, m, bg; r, t)
end

@inline function _apply_collision(
        v::SVector{3, T}, r, t, dt, p, c::CoulombCollision, rng::_ParticleRNG
    ) where {T}
    bg = c.background
    n_b = T(_eval_scalar(bg.n, r, t))
    n_b <= zero(T) && return v, rng, Int32(0)

    m = _particle_mass(p, T)
    q2m = T(p.q2m)
    T_b = max(zero(T), T(_eval_scalar(bg.T, r, t)))
    u_b = SVector{3, T}(_eval_vec(bg.u, r, t))
    lnΛ = T(_eval_scalar(bg.coulomb_log, r, t))

    qb = T(bg.q)
    mb = T(bg.m)
    eps0 = T(bg.eps0)
    Γ = _coulomb_gamma(q2m, qb, eps0, n_b, lnΛ)
    mass_ratio = m / mb
    vth = T_b > zero(T) ? sqrt(T(2) * (T(bg.kB) / mb) * T_b) : zero(T)

    w = v - u_b
    wmag0 = hypot(w[1], w[2], w[3])
    ν_s0, C_par0, C_perp1_0 = _coulomb_substep_coeffs(wmag0, Γ, mass_ratio, vth, T_b)
    # Estimate effective scattering/slowing rate for substep count; at w = 0 use vth scale.
    w2_scale = wmag0 > zero(T) ? wmag0 * wmag0 : max(vth * vth, floatmin(T))
    ν_diff_est = max(C_par0, C_perp1_0) / w2_scale
    ν_est = max(ν_s0, ν_diff_est)
    ratio = ν_est * T(dt) / T(c.substep_tol)
    k = if !(ratio > one(T))
        Int32(1)
    elseif ratio >= T(c.max_substeps)
        c.max_substeps
    else
        ceil(Int32, ratio)
    end
    δt = T(dt) / T(k)

    for _ in 1:k
        wmag = hypot(w[1], w[2], w[3])
        ν_s, C_par, C_perp1 = _coulomb_substep_coeffs(wmag, Γ, mass_ratio, vth, T_b)
        α = ν_s * δt
        c1 = exp(-α)
        δt_eff = if α > T(1.0e-6)
            (-expm1(-T(2) * α)) / (T(2) * ν_s)
        else
            δt * (one(T) - α)
        end
        if wmag > zero(T)
            ŵ = w / wmag
            e1, e2 = _unit_perp_vectors(ŵ)
        else
            ŵ = SVector{3, T}(zero(T), zero(T), one(T))
            e1 = SVector{3, T}(one(T), zero(T), zero(T))
            e2 = SVector{3, T}(zero(T), one(T), zero(T))
        end
        ξ, rng = _randn3(T, rng)
        σ_par = sqrt(max(zero(T), C_par * δt_eff))
        σ_perp = sqrt(max(zero(T), C_perp1 * δt_eff))
        w = c1 * w + (σ_par * ξ[1]) * ŵ + (σ_perp * ξ[2]) * e1 + (σ_perp * ξ[3]) * e2
    end
    return u_b + w, rng, Int32(0)
end

# --- Part B: Neutral-Gas Monte Carlo Collisions (MCC) ---

"""
    AbstractCrossSection

Abstract supertype for `isbits`-friendly energy-dependent cross sections `σ(E_cm)` [m²],
where `E_cm` is the center-of-mass kinetic energy [J].
"""
abstract type AbstractCrossSection end

"""
    ConstantCrossSection(σ0)

Constant hard-sphere collision cross section `σ(E_cm) = σ0` [m²].
"""
struct ConstantCrossSection{T <: AbstractFloat} <: AbstractCrossSection
    σ0::T
    function ConstantCrossSection{T}(σ0::T) where {T <: AbstractFloat}
        σ0 >= 0 || throw(ArgumentError("Cross section `σ0` must be non-negative; got $σ0."))
        return new{T}(σ0)
    end
end

function ConstantCrossSection(σ0::Real)
    T = float(typeof(σ0))
    return ConstantCrossSection{T}(T(σ0))
end

@inline (cs::ConstantCrossSection{T})(E::Real) where {T} = E >= 0 ? T(cs.σ0) : zero(T)

"""
    PowerLawCrossSection(σ0, E0, α; E_min = 0.0, σ_max = Inf)

Power-law collision cross section `σ(E_cm) = min(σ_max, σ0 * (E_cm / E0)^α)` for
`E_cm > E_min` and `0` otherwise.
"""
struct PowerLawCrossSection{T <: AbstractFloat} <: AbstractCrossSection
    σ0::T
    E0::T
    α::T
    E_min::T
    σ_max::T
    function PowerLawCrossSection{T}(
            σ0::T, E0::T, α::T, E_min::T, σ_max::T
        ) where {T <: AbstractFloat}
        σ0 >= 0 || throw(ArgumentError("`σ0` must be non-negative; got $σ0."))
        E0 > 0 || throw(ArgumentError("Reference energy `E0` must be positive; got $E0."))
        E_min >= 0 || throw(ArgumentError("`E_min` must be non-negative; got $E_min."))
        σ_max > 0 || throw(ArgumentError("`σ_max` must be positive; got $σ_max."))
        return new{T}(σ0, E0, α, E_min, σ_max)
    end
end

function PowerLawCrossSection(
        σ0::Real, E0::Real, α::Real; E_min::Real = 0.0, σ_max::Real = Inf
    )
    T = float(promote_type(typeof(σ0), typeof(E0), typeof(α), typeof(E_min), typeof(σ_max)))
    return PowerLawCrossSection{T}(T(σ0), T(E0), T(α), T(E_min), T(σ_max))
end

@inline function (cs::PowerLawCrossSection{T})(E::Real) where {T}
    E_T = T(E)
    E_T > cs.E_min || return zero(T)
    val = cs.σ0 * (E_T / cs.E0)^cs.α
    return min(cs.σ_max, val)
end

"""
    TabulatedCrossSection(energies, sigmas)

Piecewise-linear cross section `σ(E_cm)` [m²] over strictly increasing center-of-mass
energies `energies` [J], returning `0` below `energies[1]` and clamping to `sigmas[end]`
above `energies[end]`. GPU-adaptable via `Adapt.adapt`.
"""
struct TabulatedCrossSection{E <: AbstractVector, S <: AbstractVector} <: AbstractCrossSection
    energies::E
    sigmas::S
    global function _raw_tabulated_cs(
            energies::E, sigmas::S
        ) where {E <: AbstractVector, S <: AbstractVector}
        return new{E, S}(energies, sigmas)
    end
end

function TabulatedCrossSection(energies::AbstractVector, sigmas::AbstractVector)
    length(energies) >= 2 ||
        throw(ArgumentError("`energies` must have at least 2 points."))
    length(energies) == length(sigmas) ||
        throw(DimensionMismatch("`energies` and `sigmas` must have the same length."))
    issorted(energies; lt = <=) ||
        throw(ArgumentError("`energies` must be strictly increasing."))
    all(>=(0), sigmas) ||
        throw(ArgumentError("`sigmas` must be non-negative."))
    T = float(promote_type(eltype(energies), eltype(sigmas)))
    return _raw_tabulated_cs(Vector{T}(energies), Vector{T}(sigmas))
end

function Adapt.adapt_structure(to, cs::TabulatedCrossSection)
    return _raw_tabulated_cs(Adapt.adapt(to, cs.energies), Adapt.adapt(to, cs.sigmas))
end

@inline function (cs::TabulatedCrossSection)(E::Real)
    energies = cs.energies
    sigmas = cs.sigmas
    T = promote_type(eltype(sigmas), typeof(E))
    n = Int32(length(energies))
    E_T = T(E)
    @inbounds begin
        E_T < T(energies[1]) && return zero(T)
        E_T >= T(energies[n]) && return T(sigmas[n])
        lo = Int32(1)
        hi = n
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
        w = (E_T - e0) / (e1 - e0)
        return muladd(w, T(sigmas[hi]) - T(sigmas[lo]), T(sigmas[lo]))
    end
end

"""
    AbstractMCCChannel

Abstract supertype for neutral-gas Monte Carlo collision reaction channels.
"""
abstract type AbstractMCCChannel end

"""
    ElasticCollision(sigma)

Isotropic center-of-mass elastic scattering channel with cross section `sigma(E_cm)`.
"""
struct ElasticCollision{S} <: AbstractMCCChannel
    sigma::S
end

Adapt.adapt_structure(to, ch::ElasticCollision) = ElasticCollision(Adapt.adapt(to, ch.sigma))

"""
    ChargeExchangeCollision(sigma)

Resonant charge-exchange channel replacing the particle velocity with the sampled
background neutral velocity, using cross section `sigma(E_cm)`.
"""
struct ChargeExchangeCollision{S} <: AbstractMCCChannel
    sigma::S
end

Adapt.adapt_structure(to, ch::ChargeExchangeCollision) =
    ChargeExchangeCollision(Adapt.adapt(to, ch.sigma))

"""
    ExcitationCollision(sigma, ΔE)

Inelastic threshold excitation channel losing center-of-mass kinetic energy `ΔE` [J] and
scattering isotropically in the center-of-mass frame.
"""
struct ExcitationCollision{S, T <: AbstractFloat} <: AbstractMCCChannel
    sigma::S
    ΔE::T
    function ExcitationCollision{S, T}(sigma::S, ΔE::T) where {S, T <: AbstractFloat}
        ΔE > 0 || throw(ArgumentError("Excitation threshold `ΔE` must be positive; got $ΔE."))
        return new{S, T}(sigma, ΔE)
    end
end

function ExcitationCollision(sigma, ΔE::Real)
    T = float(typeof(ΔE))
    return ExcitationCollision{typeof(sigma), T}(sigma, T(ΔE))
end

Adapt.adapt_structure(to, ch::ExcitationCollision) =
    ExcitationCollision(Adapt.adapt(to, ch.sigma), ch.ΔE)

"""
    IonizationCollision(sigma, E_ion; energy_share = 0.5)

Electron- or heavy-particle-impact ionization channel subtracting threshold `E_ion` [J]
from the center-of-mass kinetic energy and allocating fraction `1 - energy_share` of the
post-threshold energy to the scattered primary relative speed.
"""
struct IonizationCollision{S, T <: AbstractFloat} <: AbstractMCCChannel
    sigma::S
    E_ion::T
    energy_share::T
    function IonizationCollision{S, T}(
            sigma::S, E_ion::T, energy_share::T
        ) where {S, T <: AbstractFloat}
        E_ion > 0 ||
            throw(ArgumentError("Ionization threshold `E_ion` must be positive; got $E_ion."))
        0 <= energy_share <= 1 ||
            throw(ArgumentError("`energy_share` must lie in [0, 1]; got $energy_share."))
        return new{S, T}(sigma, E_ion, energy_share)
    end
end

function IonizationCollision(sigma, E_ion::Real; energy_share::Real = 0.5)
    T = float(promote_type(typeof(E_ion), typeof(energy_share)))
    return IonizationCollision{typeof(sigma), T}(sigma, T(E_ion), T(energy_share))
end

Adapt.adapt_structure(to, ch::IonizationCollision) =
    IonizationCollision(Adapt.adapt(to, ch.sigma), ch.E_ion; energy_share = ch.energy_share)

@inline _channel_sigma(ch::ElasticCollision, E_cm::T) where {T} = max(zero(T), T(ch.sigma(E_cm)))
@inline _channel_sigma(ch::ChargeExchangeCollision, E_cm::T) where {T} =
    max(zero(T), T(ch.sigma(E_cm)))
@inline function _channel_sigma(ch::ExcitationCollision, E_cm::T) where {T}
    E_cm > T(ch.ΔE) || return zero(T)
    return max(zero(T), T(ch.sigma(E_cm)))
end
@inline function _channel_sigma(ch::IonizationCollision, E_cm::T) where {T}
    E_cm > T(ch.E_ion) || return zero(T)
    return max(zero(T), T(ch.sigma(E_cm)))
end

@inline function _reduced_mass(m::T, m_n::T) where {T}
    # Divide before multiplying to avoid SI mass-product underflow in Float32.
    return m <= m_n ? m / (one(T) + m / m_n) : m_n / (one(T) + m_n / m)
end

@inline function _cm_isotropic_scatter(
        v::SVector{3, T}, v_n::SVector{3, T}, m::T, m_n::T, g_new::T, rng::_ParticleRNG
    ) where {T}
    inv_mtot = inv(m + m_n)
    f_p = m * inv_mtot
    f_n = m_n * inv_mtot
    v_cm = f_p * v + f_n * v_n
    n̂, rng_next = _sample_unit_sphere(T, rng)
    return v_cm + (f_n * g_new) * n̂, rng_next
end

@inline function _scatter_channel(
        ::ElasticCollision, v::SVector{3, T}, v_n::SVector{3, T},
        g::T, E_cm::T, m::T, m_n::T, μ::T, rng::_ParticleRNG
    ) where {T}
    return _cm_isotropic_scatter(v, v_n, m, m_n, g, rng)
end

@inline function _scatter_channel(
        ::ChargeExchangeCollision, v::SVector{3, T}, v_n::SVector{3, T},
        g::T, E_cm::T, m::T, m_n::T, μ::T, rng::_ParticleRNG
    ) where {T}
    return v_n, rng
end

@inline function _scatter_channel(
        ch::ExcitationCollision, v::SVector{3, T}, v_n::SVector{3, T},
        g::T, E_cm::T, m::T, m_n::T, μ::T, rng::_ParticleRNG
    ) where {T}
    E_rem = max(zero(T), E_cm - T(ch.ΔE))
    g_new = sqrt(T(2) * (E_rem / μ))
    return _cm_isotropic_scatter(v, v_n, m, m_n, g_new, rng)
end

@inline function _scatter_channel(
        ch::IonizationCollision, v::SVector{3, T}, v_n::SVector{3, T},
        g::T, E_cm::T, m::T, m_n::T, μ::T, rng::_ParticleRNG
    ) where {T}
    E_rem = max(zero(T), (one(T) - T(ch.energy_share)) * (E_cm - T(ch.E_ion)))
    g_new = sqrt(T(2) * (E_rem / μ))
    return _cm_isotropic_scatter(v, v_n, m, m_n, g_new, rng)
end

"""
    MCCCollision(background::BackgroundNeutral, channels::AbstractMCCChannel...; ν_max = nothing)

Monte Carlo Collision (MCC) model against [`BackgroundNeutral`](@ref) `background` with one
or more [`AbstractMCCChannel`](@ref) reactions.

When `ν_max` [s⁻¹] is supplied, uses Vahedi–Surendra / Skullerud continuous-time Poisson
thinning (the null-collision method) so particles skip neutral/cross-section evaluations when
the Poisson wait exceeds `dt` and can experience multiple events in one step without
saturation bias. `ν_max` must upper-bound the sampled total rate `∑_k n_n σ_k(E_cm) |v - v_n|`;
exceeding `ν_max` raises an error. When `ν_max = nothing`, evaluates `P = 1 - exp(-ν_tot dt)`
directly per step.
"""
struct MCCCollision{BG <: BackgroundNeutral, CH <: Tuple, NM <: Union{Nothing, AbstractFloat}} <:
    AbstractCollisionModel
    background::BG
    channels::CH
    ν_max::NM
end

function MCCCollision(
        bg::BackgroundNeutral, channels::AbstractMCCChannel...;
        ν_max::Union{Nothing, Real} = nothing
    )
    !isempty(channels) ||
        throw(ArgumentError("MCCCollision requires at least one collision channel."))
    ν_max_val = if ν_max === nothing
        nothing
    else
        ν_max > 0 || throw(ArgumentError("Null-collision bound `ν_max` must be positive."))
        float(ν_max)
    end
    return MCCCollision{typeof(bg), typeof(channels), typeof(ν_max_val)}(
        bg, channels, ν_max_val
    )
end

function Adapt.adapt_structure(to, mcc::MCCCollision)
    return MCCCollision(
        Adapt.adapt(to, mcc.background),
        map(ch -> Adapt.adapt(to, ch), mcc.channels),
        mcc.ν_max
    )
end

@inline function _sample_neutral_velocity(
        ::Type{T}, u_n::SVector{3, T}, T_n::T, m_n::T, kB::T, rng::_ParticleRNG
    ) where {T}
    T_n <= zero(T) && return u_n, rng
    ξ, rng_next = _randn3(T, rng)
    return u_n + sqrt((kB / m_n) * T_n) * ξ, rng_next
end

@inline _mcc_total_rate(::Tuple{}, n_n::T, g::T, E_cm::T) where {T} = zero(T)
@inline function _mcc_total_rate(
        channels::Tuple{C, Vararg}, n_n::T, g::T, E_cm::T
    ) where {C, T}
    ν1 = n_n * _channel_sigma(channels[1], E_cm) * g
    return ν1 + _mcc_total_rate(Base.tail(channels), n_n, g, E_cm)
end

@inline function _mcc_select_and_scatter(
        channels::Tuple{C}, r_target::T, acc::T,
        n_n::T, g::T, E_cm::T, v::SVector{3, T}, v_n::SVector{3, T},
        m::T, m_n::T, μ::T, rng::_ParticleRNG
    ) where {C, T}
    return _scatter_channel(channels[1], v, v_n, g, E_cm, m, m_n, μ, rng)
end

@inline function _mcc_select_and_scatter(
        channels::Tuple{C1, C2, Vararg}, r_target::T, acc::T,
        n_n::T, g::T, E_cm::T, v::SVector{3, T}, v_n::SVector{3, T},
        m::T, m_n::T, μ::T, rng::_ParticleRNG
    ) where {C1, C2, T}
    ν1 = n_n * _channel_sigma(channels[1], E_cm) * g
    acc_next = acc + ν1
    if r_target <= acc_next
        return _scatter_channel(channels[1], v, v_n, g, E_cm, m, m_n, μ, rng)
    end
    return _mcc_select_and_scatter(
        Base.tail(channels), r_target, acc_next, n_n, g, E_cm, v, v_n, m, m_n, μ, rng
    )
end

@inline function _apply_collision(
        v::SVector{3, T}, r, t, dt, p, mcc::MCCCollision, rng::_ParticleRNG
    ) where {T}
    dt_T = T(dt)
    bg = mcc.background
    m = _particle_mass(p, T)
    m_n = T(bg.m)
    μ = _reduced_mass(m, m_n)
    kB = T(bg.kB)

    if mcc.ν_max === nothing
        n_n = T(_eval_scalar(bg.n, r, t))
        n_n <= zero(T) && return v, rng, Int32(0)
        T_n = max(zero(T), T(_eval_scalar(bg.T, r, t)))
        u_n = SVector{3, T}(_eval_vec(bg.u, r, t))
        v_n, rng = _sample_neutral_velocity(T, u_n, T_n, m_n, kB, rng)
        w = v - v_n
        g = hypot(w[1], w[2], w[3])
        E_cm = T(0.5) * μ * (g * g)
        ν_tot = _mcc_total_rate(mcc.channels, n_n, g, E_cm)
        ν_tot <= zero(T) && return v, rng, Int32(0)

        P_coll = -expm1(-ν_tot * dt_T)
        u, rng = _rand_open(T, rng)
        u < P_coll || return v, rng, Int32(0)

        r_target = (u / P_coll) * ν_tot
        v_new, rng = _mcc_select_and_scatter(
            mcc.channels, r_target, zero(T), n_n, g, E_cm, v, v_n, m, m_n, μ, rng
        )
        return v_new, rng, Int32(1)
    else
        ν_max = T(mcc.ν_max)
        u1, rng = _rand_open(T, rng)
        τ = -log(u1) / ν_max
        τ < dt_T || return v, rng, Int32(0)

        n_n = T(_eval_scalar(bg.n, r, t))
        n_n <= zero(T) && return v, rng, Int32(0)
        T_n = max(zero(T), T(_eval_scalar(bg.T, r, t)))
        u_n = SVector{3, T}(_eval_vec(bg.u, r, t))

        v_cur = v
        n_coll = Int32(0)
        while τ < dt_T
            v_n, rng = _sample_neutral_velocity(T, u_n, T_n, m_n, kB, rng)
            w = v_cur - v_n
            g = hypot(w[1], w[2], w[3])
            E_cm = T(0.5) * μ * (g * g)
            ν_tot = _mcc_total_rate(mcc.channels, n_n, g, E_cm)
            ν_tot > ν_max && error(
                "MCCCollision sampled total collision rate exceeded ν_max; " *
                    "increase ν_max or use ν_max = nothing."
            )
            u2, rng = _rand_open(T, rng)
            r_target = u2 * ν_max
            if r_target < ν_tot
                v_cur, rng = _mcc_select_and_scatter(
                    mcc.channels, r_target, zero(T), n_n, g, E_cm,
                    v_cur, v_n, m, m_n, μ, rng
                )
                n_coll += Int32(1)
            end
            u3, rng = _rand_open(T, rng)
            τ += -log(u3) / ν_max
        end
        return v_cur, rng, n_coll
    end
end
