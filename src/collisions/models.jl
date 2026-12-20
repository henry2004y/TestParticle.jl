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

@inline function _apply_collision_state(
        v, r, t, dt, p, ::NoCollision, rng::_ParticleRNG, state::Int8,
        ::AbstractCollisionRecorder = NoRecorder(),
    )
    return v, rng, Int32(0), state
end

@inline function _apply_collision(v, r, t, dt, p, model::AbstractCollisionModel, rng::_ParticleRNG)
    v_new, rng_next, n_coll, _ = _apply_collision_state(
        v, r, t, dt, p, model, rng, Int8(1)
    )
    return v_new, rng_next, n_coll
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

@inline _apply_composite(
    ::Tuple{}, v, r, t, dt, p, rng::_ParticleRNG, ncoll::Int32, state::Int8,
    ::AbstractCollisionRecorder,
) = (v, rng, ncoll, state)
@inline function _apply_composite(
        models::Tuple{M, Vararg}, v, r, t, dt, p, rng::_ParticleRNG, ncoll::Int32,
        state::Int8, recorder::AbstractCollisionRecorder,
    ) where {M}
    v1, rng1, c1, state1 = _apply_collision_state(
        v, r, t, dt, p, models[1], rng, state, recorder
    )
    return _apply_composite(
        Base.tail(models), v1, r, t, dt, p, rng1, ncoll + c1, state1, recorder
    )
end

@inline function _apply_collision_state(
        v, r, t, dt, p, c::CompositeCollision, rng::_ParticleRNG, state::Int8,
        recorder::AbstractCollisionRecorder = NoRecorder(),
    )
    return _apply_composite(c.models, v, r, t, dt, p, rng, Int32(0), state, recorder)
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

@inline function _apply_collision_state(
        v::SVector{3, T}, r, t, dt, p, c::LangevinCollision, rng::_ParticleRNG, state::Int8,
        ::AbstractCollisionRecorder = NoRecorder(),
    ) where {T}
    ν_loc = T(_eval_scalar(c.ν, r, t))
    ν_loc <= zero(T) && return v, rng, Int32(0), state
    T_loc = max(zero(T), T(_eval_scalar(c.T, r, t)))
    u_loc = SVector{3, T}(_eval_vec(c.u, r, t))
    m = _particle_mass(p, T)
    x = ν_loc * T(dt)
    c1 = exp(-x)
    σ = sqrt(((T(c.kB) / m) * T_loc) * max(zero(T), -expm1(-T(2) * x)))
    ξ, rng_next = _randn3(T, rng)
    v_new = u_loc + c1 * (v - u_loc) + σ * ξ
    return v_new, rng_next, Int32(0), state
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

@inline function _coulomb_local_state(
        v::SVector{3, T}, r, t, m::T, q2m::T, bg::BackgroundPlasma, n_b::T
    ) where {T}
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
    return (; Γ, mass_ratio, vth, T_b, u_b, w, ν_est)
end

@inline function _apply_collision_state(
        v::SVector{3, T}, r, t, dt, p, c::CoulombCollision, rng::_ParticleRNG, state::Int8,
        ::AbstractCollisionRecorder = NoRecorder(),
    ) where {T}
    state == Int8(0) && return v, rng, Int32(0), state
    bg = c.background
    n_b = T(_eval_scalar(bg.n, r, t))
    n_b <= zero(T) && return v, rng, Int32(0), state

    m = _particle_mass(p, T)
    q2m = T(state) * T(p.q2m)
    loc = _coulomb_local_state(v, r, t, m, q2m, bg, n_b)
    (; Γ, mass_ratio, vth, T_b, u_b, w, ν_est) = loc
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
    return u_b + w, rng, Int32(0), state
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

"""
    SpeedCrossSection(sigma_v, m_p, m_n)
    SpeedCrossSection(sigma_v; μ)

Adapter wrapping a relative-speed-dependent cross section `sigma_v(g)` [m²] (where `g`
is the relative speed `|v - v_n|` [m/s]) as an [`AbstractCrossSection`](@ref) taking
center-of-mass kinetic energy `E_cm = 0.5 * μ * g^2` [J].
"""
struct SpeedCrossSection{F, T <: AbstractFloat} <: AbstractCrossSection
    sigma_v::F
    inv_mu::T
end

function SpeedCrossSection(sigma_v, m_p::Real, m_n::Real)
    (isfinite(m_p) && m_p > 0) ||
        throw(ArgumentError("Projectile mass `m_p` must be positive and finite; got $m_p."))
    (isfinite(m_n) && m_n > 0) ||
        throw(ArgumentError("Neutral mass `m_n` must be positive and finite; got $m_n."))
    T = float(promote_type(typeof(m_p), typeof(m_n)))
    μ = _reduced_mass(T(m_p), T(m_n))
    return SpeedCrossSection{typeof(sigma_v), T}(sigma_v, inv(μ))
end

function SpeedCrossSection(sigma_v; μ::Real)
    (isfinite(μ) && μ > 0) ||
        throw(ArgumentError("Reduced mass `μ` must be positive and finite; got $μ."))
    T = float(typeof(μ))
    return SpeedCrossSection{typeof(sigma_v), T}(sigma_v, inv(T(μ)))
end

function Adapt.adapt_structure(to, cs::SpeedCrossSection)
    return SpeedCrossSection(Adapt.adapt(to, cs.sigma_v), cs.inv_mu)
end

@inline function (cs::SpeedCrossSection{F, T})(E_cm::Real) where {F, T}
    E_T = T(E_cm)
    E_T > zero(T) || return zero(T)
    g = sqrt(T(2) * E_T * cs.inv_mu)
    return max(zero(T), T(cs.sigma_v(g)))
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
    ElasticCollision(sigma; scattering = IsotropicScattering())

Elastic scattering channel with cross section `sigma(E_cm)` and center-of-mass angular
[`AbstractScatteringLaw`](@ref) `scattering`.
"""
struct ElasticCollision{S, L <: AbstractScatteringLaw} <: AbstractMCCChannel
    sigma::S
    scattering::L
end

function ElasticCollision(
        sigma; scattering::AbstractScatteringLaw = IsotropicScattering()
    )
    return ElasticCollision{typeof(sigma), typeof(scattering)}(sigma, scattering)
end

Adapt.adapt_structure(to, ch::ElasticCollision) = ElasticCollision(
    Adapt.adapt(to, ch.sigma); scattering = Adapt.adapt(to, ch.scattering)
)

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
    ExcitationCollision(sigma, ΔE; scattering = IsotropicScattering())

Inelastic threshold excitation channel losing center-of-mass kinetic energy `ΔE` [J] and
scattering via `scattering` ([`IsotropicScattering()`](@ref) by default, or
[`ForwardScattering()`](@ref) for ASPEN-style beams).
"""
struct ExcitationCollision{S, T <: AbstractFloat, L <: AbstractScatteringLaw} <:
    AbstractMCCChannel
    sigma::S
    ΔE::T
    scattering::L
    function ExcitationCollision{S, T, L}(
            sigma::S, ΔE::T, scattering::L
        ) where {S, T <: AbstractFloat, L <: AbstractScatteringLaw}
        ΔE > 0 || throw(ArgumentError("Excitation threshold `ΔE` must be positive; got $ΔE."))
        return new{S, T, L}(sigma, ΔE, scattering)
    end
end

function ExcitationCollision(
        sigma, ΔE::Real; scattering::AbstractScatteringLaw = IsotropicScattering()
    )
    T = float(typeof(ΔE))
    return ExcitationCollision{typeof(sigma), T, typeof(scattering)}(
        sigma, T(ΔE), scattering
    )
end

Adapt.adapt_structure(to, ch::ExcitationCollision) = ExcitationCollision(
    Adapt.adapt(to, ch.sigma), ch.ΔE; scattering = Adapt.adapt(to, ch.scattering)
)

"""
    IonizationCollision(
        sigma, E_ion;
        energy_share = 0.5, secondary = nothing, scattering = IsotropicScattering()
    )

Electron- or heavy-particle-impact ionization channel subtracting threshold `E_ion` [J]
from the center-of-mass kinetic energy and sampling secondary-electron energy via
`secondary` ([`FixedEnergyShare(energy_share)`](@ref) when `secondary === nothing`).
"""
struct IonizationCollision{
        S, T <: AbstractFloat, M <: AbstractSecondaryEnergyModel, L <: AbstractScatteringLaw,
    } <: AbstractMCCChannel
    sigma::S
    E_ion::T
    secondary::M
    scattering::L
    function IonizationCollision{S, T, M, L}(
            sigma::S, E_ion::T, secondary::M, scattering::L
        ) where {S, T <: AbstractFloat, M <: AbstractSecondaryEnergyModel, L <: AbstractScatteringLaw}
        E_ion > 0 ||
            throw(ArgumentError("Ionization threshold `E_ion` must be positive; got $E_ion."))
        return new{S, T, M, L}(sigma, E_ion, secondary, scattering)
    end
end

function IonizationCollision(
        sigma, E_ion::Real;
        energy_share::Real = 0.5,
        secondary::Union{Nothing, AbstractSecondaryEnergyModel} = nothing,
        scattering::AbstractScatteringLaw = IsotropicScattering(),
    )
    sec = secondary === nothing ? FixedEnergyShare(energy_share) : secondary
    T = float(typeof(E_ion))
    return IonizationCollision{typeof(sigma), T, typeof(sec), typeof(scattering)}(
        sigma, T(E_ion), sec, scattering
    )
end

function Base.getproperty(ch::IonizationCollision, sym::Symbol)
    if sym === :energy_share
        sec = getfield(ch, :secondary)
        return sec isa FixedEnergyShare ? sec.share : nothing
    end
    return getfield(ch, sym)
end

Adapt.adapt_structure(to, ch::IonizationCollision) = IonizationCollision(
    Adapt.adapt(to, ch.sigma),
    ch.E_ion;
    secondary = Adapt.adapt(to, ch.secondary),
    scattering = Adapt.adapt(to, ch.scattering),
)

"""
    ElectronCaptureCollision(sigma, ΔE = 0.0; new_state = Int8(0), scattering = ForwardScattering())

Projectile electron-capture channel (e.g., `H⁺ + M -> H⁰ + M⁺`) subtracting inelastic
defect `ΔE` [J] from the center-of-mass kinetic energy, scattering via `scattering`, and
switching the tracked projectile charge-state multiplier to `new_state` (default `0`).
"""
struct ElectronCaptureCollision{S, T <: AbstractFloat, L <: AbstractScatteringLaw} <:
    AbstractMCCChannel
    sigma::S
    ΔE::T
    new_state::Int8
    scattering::L
    function ElectronCaptureCollision{S, T, L}(
            sigma::S, ΔE::T, new_state::Int8, scattering::L
        ) where {S, T <: AbstractFloat, L <: AbstractScatteringLaw}
        ΔE >= 0 || throw(ArgumentError("Capture defect `ΔE` must be non-negative; got $ΔE."))
        return new{S, T, L}(sigma, ΔE, new_state, scattering)
    end
end

function ElectronCaptureCollision(
        sigma, ΔE::Real = 0.0;
        new_state::Integer = Int8(0),
        scattering::AbstractScatteringLaw = ForwardScattering(),
    )
    T = float(typeof(ΔE))
    return ElectronCaptureCollision{typeof(sigma), T, typeof(scattering)}(
        sigma, T(ΔE), Int8(new_state), scattering
    )
end

Adapt.adapt_structure(to, ch::ElectronCaptureCollision) = ElectronCaptureCollision(
    Adapt.adapt(to, ch.sigma),
    ch.ΔE;
    new_state = ch.new_state,
    scattering = Adapt.adapt(to, ch.scattering),
)

"""
    ElectronStrippingCollision(
        sigma, E_strip;
        new_state = Int8(1), secondary = FixedEnergyShare(0.0), scattering = ForwardScattering()
    )

Projectile electron-stripping channel (e.g., `H⁰ + M -> H⁺ + M + e⁻`) subtracting
stripping threshold `E_strip` [J] plus secondary energy sampled from `secondary`,
scattering via `scattering`, and switching the projectile charge-state multiplier to
`new_state` (default `1`).
"""
struct ElectronStrippingCollision{
        S, T <: AbstractFloat, M <: AbstractSecondaryEnergyModel, L <: AbstractScatteringLaw,
    } <: AbstractMCCChannel
    sigma::S
    E_strip::T
    new_state::Int8
    secondary::M
    scattering::L
    function ElectronStrippingCollision{S, T, M, L}(
            sigma::S, E_strip::T, new_state::Int8, secondary::M, scattering::L
        ) where {S, T <: AbstractFloat, M <: AbstractSecondaryEnergyModel, L <: AbstractScatteringLaw}
        E_strip > 0 ||
            throw(ArgumentError("Stripping threshold `E_strip` must be positive; got $E_strip."))
        return new{S, T, M, L}(sigma, E_strip, new_state, secondary, scattering)
    end
end

function ElectronStrippingCollision(
        sigma, E_strip::Real;
        new_state::Integer = Int8(1),
        secondary::AbstractSecondaryEnergyModel = FixedEnergyShare(0.0),
        scattering::AbstractScatteringLaw = ForwardScattering(),
    )
    T = float(typeof(E_strip))
    return ElectronStrippingCollision{typeof(sigma), T, typeof(secondary), typeof(scattering)}(
        sigma, T(E_strip), Int8(new_state), secondary, scattering
    )
end

Adapt.adapt_structure(to, ch::ElectronStrippingCollision) = ElectronStrippingCollision(
    Adapt.adapt(to, ch.sigma),
    ch.E_strip;
    new_state = ch.new_state,
    secondary = Adapt.adapt(to, ch.secondary),
    scattering = Adapt.adapt(to, ch.scattering),
)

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
@inline function _channel_sigma(ch::ElectronCaptureCollision, E_cm::T) where {T}
    ch.ΔE > zero(ch.ΔE) && !(E_cm > T(ch.ΔE)) && return zero(T)
    return max(zero(T), T(ch.sigma(E_cm)))
end
@inline function _channel_sigma(ch::ElectronStrippingCollision, E_cm::T) where {T}
    E_cm > T(ch.E_strip) || return zero(T)
    return max(zero(T), T(ch.sigma(E_cm)))
end

@inline function _reduced_mass(m::T, m_n::T) where {T}
    # Divide before multiplying to avoid SI mass-product underflow in Float32.
    return m <= m_n ? m / (one(T) + m / m_n) : m_n / (one(T) + m_n / m)
end

@inline function _cm_scatter(
        law::AbstractScatteringLaw, v::SVector{3, T}, v_n::SVector{3, T},
        w::SVector{3, T}, g::T, E_cm::T, m::T, m_n::T, g_new::T, rng::_ParticleRNG
    ) where {T}
    inv_mtot = inv(m + m_n)
    f_p = m * inv_mtot
    f_n = m_n * inv_mtot
    v_cm = f_p * v + f_n * v_n
    n̂, rng_next = _sample_cm_direction(law, w, g, E_cm, rng)
    return v_cm + (f_n * g_new) * n̂, rng_next
end

@inline _reaction_kind(::AbstractMCCChannel) = REACTION_OTHER
@inline _reaction_kind(::ElasticCollision) = REACTION_ELASTIC
@inline _reaction_kind(::ChargeExchangeCollision) = REACTION_CHARGE_EXCHANGE
@inline _reaction_kind(::ExcitationCollision) = REACTION_EXCITATION
@inline _reaction_kind(::IonizationCollision) = REACTION_IONIZATION
@inline _reaction_kind(::ElectronCaptureCollision) = REACTION_CAPTURE
@inline _reaction_kind(::ElectronStrippingCollision) = REACTION_STRIPPING

@inline function _scatter_channel(
        ch::ElasticCollision, v::SVector{3, T}, v_n::SVector{3, T},
        w::SVector{3, T}, g::T, E_cm::T, m::T, m_n::T, μ::T, rng::_ParticleRNG, state::Int8
    ) where {T}
    v_new, rng_next = _cm_scatter(ch.scattering, v, v_n, w, g, E_cm, m, m_n, g, rng)
    return v_new, rng_next, state, zero(T)
end

@inline function _scatter_channel(
        ::ChargeExchangeCollision, v::SVector{3, T}, v_n::SVector{3, T},
        w::SVector{3, T}, g::T, E_cm::T, m::T, m_n::T, μ::T, rng::_ParticleRNG, state::Int8
    ) where {T}
    return v_n, rng, state, zero(T)
end

@inline function _scatter_channel(
        ch::ExcitationCollision, v::SVector{3, T}, v_n::SVector{3, T},
        w::SVector{3, T}, g::T, E_cm::T, m::T, m_n::T, μ::T, rng::_ParticleRNG, state::Int8
    ) where {T}
    E_rem = max(zero(T), E_cm - T(ch.ΔE))
    g_new = sqrt(T(2) * (E_rem / μ))
    v_new, rng_next = _cm_scatter(ch.scattering, v, v_n, w, g, E_cm, m, m_n, g_new, rng)
    return v_new, rng_next, state, zero(T)
end

@inline function _scatter_channel(
        ch::IonizationCollision, v::SVector{3, T}, v_n::SVector{3, T},
        w::SVector{3, T}, g::T, E_cm::T, m::T, m_n::T, μ::T, rng::_ParticleRNG, state::Int8
    ) where {T}
    E_avail = max(zero(T), E_cm - T(ch.E_ion))
    E_sec, rng1 = _sample_secondary_energy(ch.secondary, E_cm, E_avail, rng)
    E_rem = max(zero(T), E_avail - E_sec)
    g_new = sqrt(T(2) * (E_rem / μ))
    v_new, rng_next = _cm_scatter(ch.scattering, v, v_n, w, g, E_cm, m, m_n, g_new, rng1)
    return v_new, rng_next, state, E_sec
end

@inline function _scatter_channel(
        ch::ElectronCaptureCollision, v::SVector{3, T}, v_n::SVector{3, T},
        w::SVector{3, T}, g::T, E_cm::T, m::T, m_n::T, μ::T, rng::_ParticleRNG, state::Int8
    ) where {T}
    E_rem = max(zero(T), E_cm - T(ch.ΔE))
    g_new = iszero(ch.ΔE) ? g : sqrt(T(2) * (E_rem / μ))
    v_new, rng_next = _cm_scatter(ch.scattering, v, v_n, w, g, E_cm, m, m_n, g_new, rng)
    return v_new, rng_next, ch.new_state, zero(T)
end

@inline function _scatter_channel(
        ch::ElectronStrippingCollision, v::SVector{3, T}, v_n::SVector{3, T},
        w::SVector{3, T}, g::T, E_cm::T, m::T, m_n::T, μ::T, rng::_ParticleRNG, state::Int8
    ) where {T}
    E_avail = max(zero(T), E_cm - T(ch.E_strip))
    E_sec, rng1 = _sample_secondary_energy(ch.secondary, E_cm, E_avail, rng)
    E_rem = max(zero(T), E_avail - E_sec)
    g_new = sqrt(T(2) * (E_rem / μ))
    v_new, rng_next = _cm_scatter(ch.scattering, v, v_n, w, g, E_cm, m, m_n, g_new, rng1)
    return v_new, rng_next, ch.new_state, E_sec
end

@inline function _dispatch_channel_scatter(
        ch, v::SVector{3, T}, v_n::SVector{3, T},
        w::SVector{3, T}, g::T, E_cm::T, m::T, m_n::T, μ::T, rng::_ParticleRNG, state::Int8,
        r, t, species_idx::Int16, channel_idx::Int16, recorder::AbstractCollisionRecorder,
        bg_species_idx::Int16,
    ) where {T}
    v_new, rng_next, state_next, E_sec = _scatter_channel(
        ch, v, v_n, w, g, E_cm, m, m_n, μ, rng, state
    )
    if !(recorder isa NoRecorder)
        ΔE = T(0.5) * m * (sum(abs2, v) - sum(abs2, v_new))
        _record_event!(
            recorder, t, SVector{3, T}(r[1], r[2], r[3]), v, v_new, ΔE, E_sec,
            _reaction_kind(ch), species_idx, channel_idx, state, state_next,
            v_n, m_n, bg_species_idx,
        )
    end
    return v_new, rng_next, state_next
end

"""
    MCCCollision(background::AbstractNeutralBackground, channels::AbstractMCCChannel...; ν_max = nothing)

Monte Carlo Collision (MCC) model against [`AbstractNeutralBackground`](@ref) `background`
(such as [`BackgroundNeutral`](@ref) or [`ExosphereBackground`](@ref)) with one or more
[`AbstractMCCChannel`](@ref) reactions.

When `ν_max` [s⁻¹] is supplied, uses Vahedi–Surendra / Skullerud continuous-time Poisson
thinning (the null-collision method) so particles skip neutral/cross-section evaluations when
the Poisson wait exceeds `dt` and can experience multiple events in one step without
saturation bias. `ν_max` must upper-bound the sampled total rate `∑_k n_n σ_k(E_cm) |v - v_n|`;
exceeding `ν_max` raises an error. When `ν_max = nothing`, evaluates `P = 1 - exp(-ν_tot dt)`
directly per step.
"""
struct MCCCollision{
        BG <: AbstractNeutralBackground, CH <: Tuple, NM <: Union{Nothing, AbstractFloat},
    } <: AbstractCollisionModel
    background::BG
    channels::CH
    ν_max::NM
end

function MCCCollision(
        bg::AbstractNeutralBackground, channels::AbstractMCCChannel...;
        ν_max::Union{Nothing, Real} = nothing
    )
    !isempty(channels) ||
        throw(ArgumentError("MCCCollision requires at least one collision channel."))
    ν_max_val = if ν_max === nothing
        nothing
    else
        (isfinite(ν_max) && ν_max > 0) ||
            throw(ArgumentError("Null-collision bound `ν_max` must be positive and finite."))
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

@inline function _sample_local_neutral_v(
        ::Type{T}, bg::BackgroundNeutral, loc, m_n::T, rng::_ParticleRNG
    ) where {T}
    return _sample_neutral_velocity(T, loc.u, loc.T, m_n, T(bg.kB), rng)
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
        n_n::T, w::SVector{3, T}, g::T, E_cm::T, v::SVector{3, T}, v_n::SVector{3, T},
        m::T, m_n::T, μ::T, rng::_ParticleRNG, state::Int8,
        r, t, species_idx::Int16, channel_idx::Int16, recorder::AbstractCollisionRecorder,
        bg_species_idx::Int16,
    ) where {C, T}
    return _dispatch_channel_scatter(
        channels[1], v, v_n, w, g, E_cm, m, m_n, μ, rng, state,
        r, t, species_idx, channel_idx, recorder, bg_species_idx,
    )
end

@inline function _mcc_select_and_scatter(
        channels::Tuple{C1, C2, Vararg}, r_target::T, acc::T,
        n_n::T, w::SVector{3, T}, g::T, E_cm::T, v::SVector{3, T}, v_n::SVector{3, T},
        m::T, m_n::T, μ::T, rng::_ParticleRNG, state::Int8,
        r, t, species_idx::Int16, channel_idx::Int16, recorder::AbstractCollisionRecorder,
        bg_species_idx::Int16,
    ) where {C1, C2, T}
    ν1 = n_n * _channel_sigma(channels[1], E_cm) * g
    acc_next = acc + ν1
    if r_target <= acc_next
        return _dispatch_channel_scatter(
            channels[1], v, v_n, w, g, E_cm, m, m_n, μ, rng, state,
            r, t, species_idx, channel_idx, recorder, bg_species_idx,
        )
    end
    return _mcc_select_and_scatter(
        Base.tail(channels), r_target, acc_next, n_n, w, g, E_cm, v, v_n, m, m_n, μ, rng,
        state, r, t, species_idx, channel_idx + Int16(1), recorder, bg_species_idx,
    )
end

@inline function _apply_mcc_core(
        v::SVector{3, T}, r, t, dt, p, mcc::MCCCollision, rng::_ParticleRNG, state::Int8,
        ::Val{BreakOnChange}, recorder::AbstractCollisionRecorder = NoRecorder(),
    ) where {T, BreakOnChange}
    dt_T = T(dt)
    bg = mcc.background
    m = _particle_mass(p, T)
    m_n = _neutral_mass(bg, T)
    μ = _reduced_mass(m, m_n)
    bg_idx = _neutral_component_index(bg)

    if mcc.ν_max === nothing
        loc = _neutral_local_state(bg, r, t)
        n_n = _local_neutral_n(loc)
        n_n <= zero(T) && return v, rng, Int32(0), state, zero(T)
        v_n, rng = _sample_local_neutral_v(T, bg, loc, m_n, rng)
        w = v - v_n
        g = hypot(w[1], w[2], w[3])
        E_cm = T(0.5) * μ * (g * g)
        ν_tot = _mcc_total_rate(mcc.channels, n_n, g, E_cm)
        ν_tot <= zero(T) && return v, rng, Int32(0), state, zero(T)

        P_coll = -expm1(-ν_tot * dt_T)
        u, rng = _rand_open(T, rng)
        u < P_coll || return v, rng, Int32(0), state, zero(T)

        r_target = (u / P_coll) * ν_tot
        v_new, rng, state_next = _mcc_select_and_scatter(
            mcc.channels, r_target, zero(T), n_n, w, g, E_cm, v, v_n, m, m_n, μ, rng,
            state, r, t, Int16(1), Int16(1), recorder, bg_idx,
        )
        return v_new, rng, Int32(1), state_next, zero(T)
    else
        ν_max = T(mcc.ν_max)
        (isfinite(ν_max) && ν_max > zero(T)) || error(
            "MCCCollision null-collision bound ν_max must be positive and finite in trace precision."
        )
        u1, rng = _rand_open(T, rng)
        τ = -log(u1) / ν_max
        τ < dt_T || return v, rng, Int32(0), state, zero(T)

        loc = _neutral_local_state(bg, r, t)
        n_n = _local_neutral_n(loc)
        n_n <= zero(T) && return v, rng, Int32(0), state, zero(T)

        v_cur = v
        state_cur = state
        n_coll = Int32(0)
        while τ < dt_T
            v_n, rng = _sample_local_neutral_v(T, bg, loc, m_n, rng)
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
                v_cur, rng, state_cur = _mcc_select_and_scatter(
                    mcc.channels, r_target, zero(T), n_n, w, g, E_cm,
                    v_cur, v_n, m, m_n, μ, rng, state_cur,
                    r, t, Int16(1), Int16(1), recorder, bg_idx,
                )
                n_coll += Int32(1)
                if BreakOnChange && state_cur != state
                    return v_cur, rng, n_coll, state_cur, dt_T - τ
                end
            end
            u3, rng = _rand_open(T, rng)
            τ += -log(u3) / ν_max
        end
        return v_cur, rng, n_coll, state_cur, zero(T)
    end
end

@inline function _apply_collision_state(
        v::SVector{3, T}, r, t, dt, p, mcc::MCCCollision, rng::_ParticleRNG, state::Int8,
        recorder::AbstractCollisionRecorder = NoRecorder(),
    ) where {T}
    v_out, rng_out, n_coll, state_out, _ = _apply_mcc_core(
        v, r, t, dt, p, mcc, rng, state, Val(false), recorder
    )
    return v_out, rng_out, n_coll, state_out
end

# --- Multi-Species Neutral Atmosphere & Dynamic Charge-State Dispatch ---

"""
    NeutralAtmosphere(species::MCCCollision...; ν_max = nothing)

Multi-species background neutral atmosphere combining several [`MCCCollision`](@ref)
species entries under a single joint collision probability / null-collision rate bound `ν_max`
[s⁻¹]. At each collision event, at most one species and channel is selected in proportion to
its partial rate `n_s σ_{s,k}(E_cm) |v - v_n|`.
"""
struct NeutralAtmosphere{S <: Tuple, NM <: Union{Nothing, AbstractFloat}} <:
    AbstractCollisionModel
    species::S
    ν_max::NM
end

function NeutralAtmosphere(
        species::MCCCollision...; ν_max::Union{Nothing, Real} = nothing
    )
    !isempty(species) ||
        throw(ArgumentError("NeutralAtmosphere requires at least one MCCCollision species."))
    ν_max_val = if ν_max === nothing
        nothing
    else
        (isfinite(ν_max) && ν_max > 0) ||
            throw(ArgumentError("Null-collision bound `ν_max` must be positive and finite."))
        float(ν_max)
    end
    return NeutralAtmosphere{typeof(species), typeof(ν_max_val)}(species, ν_max_val)
end

function Adapt.adapt_structure(to, natm::NeutralAtmosphere)
    return NeutralAtmosphere(map(s -> Adapt.adapt(to, s), natm.species), natm.ν_max)
end

@inline function _atmo_sample_one(
        mcc::MCCCollision, r, t, v::SVector{3, T}, m::T, rng::_ParticleRNG
    ) where {T}
    bg = mcc.background
    loc = _neutral_local_state(bg, r, t)
    n_n = _local_neutral_n(loc)
    m_n = _neutral_mass(bg, T)
    μ = _reduced_mass(m, m_n)
    if n_n <= zero(T)
        z = zero(T)
        zv = zero(SVector{3, T})
        return (n_n = z, v_n = zv, w = v, g = z, E_cm = z, m_n = m_n, μ = μ, ν_s = z), rng
    end
    v_n, rng1 = _sample_local_neutral_v(T, bg, loc, m_n, rng)
    w = v - v_n
    g = hypot(w[1], w[2], w[3])
    E_cm = T(0.5) * μ * (g * g)
    ν_s = _mcc_total_rate(mcc.channels, n_n, g, E_cm)
    return (n_n = n_n, v_n = v_n, w = w, g = g, E_cm = E_cm, m_n = m_n, μ = μ, ν_s = ν_s), rng1
end

@inline _atmo_sample_species(::Tuple{}, r, t, v, m, rng::_ParticleRNG) = ((), rng)
@inline function _atmo_sample_species(
        species::Tuple{M, Vararg}, r, t, v::SVector{3, T}, m::T, rng::_ParticleRNG
    ) where {M, T}
    s1, rng1 = _atmo_sample_one(species[1], r, t, v, m, rng)
    rest, rng_out = _atmo_sample_species(Base.tail(species), r, t, v, m, rng1)
    return (s1, rest...), rng_out
end

@inline _sum_species_rates(sampled::Tuple{S}) where {S} = sampled[1].ν_s
@inline _sum_species_rates(sampled::Tuple{S1, S2, Vararg}) where {S1, S2} =
    sampled[1].ν_s + _sum_species_rates(Base.tail(sampled))

@inline function _atmo_select_and_scatter(
        species::Tuple{M}, sampled::Tuple{S}, r_target, acc::T,
        v::SVector{3, T}, m::T, rng::_ParticleRNG, state::Int8,
        r, t, species_idx::Int16, recorder::AbstractCollisionRecorder,
    ) where {M, S, T}
    s = sampled[1]
    return _mcc_select_and_scatter(
        species[1].channels, r_target, acc, s.n_n, s.w, s.g, s.E_cm,
        v, s.v_n, m, s.m_n, s.μ, rng, state, r, t, species_idx, Int16(1), recorder,
        _neutral_component_index(species[1].background),
    )
end

@inline function _atmo_select_and_scatter(
        species::Tuple{M1, M2, Vararg}, sampled::Tuple{S1, S2, Vararg}, r_target, acc::T,
        v::SVector{3, T}, m::T, rng::_ParticleRNG, state::Int8,
        r, t, species_idx::Int16, recorder::AbstractCollisionRecorder,
    ) where {M1, M2, S1, S2, T}
    s = sampled[1]
    acc_next = acc + s.ν_s
    if r_target <= acc_next
        return _mcc_select_and_scatter(
            species[1].channels, r_target, acc, s.n_n, s.w, s.g, s.E_cm,
            v, s.v_n, m, s.m_n, s.μ, rng, state, r, t, species_idx, Int16(1), recorder,
            _neutral_component_index(species[1].background),
        )
    end
    return _atmo_select_and_scatter(
        Base.tail(species), Base.tail(sampled), r_target, acc_next, v, m, rng, state,
        r, t, species_idx + Int16(1), recorder
    )
end

@inline function _apply_atmo_core(
        v::SVector{3, T}, r, t, dt, p, natm::NeutralAtmosphere, rng::_ParticleRNG,
        state::Int8, ::Val{BreakOnChange}, recorder::AbstractCollisionRecorder = NoRecorder(),
    ) where {T, BreakOnChange}
    dt_T = T(dt)
    m = _particle_mass(p, T)
    if natm.ν_max === nothing
        sampled, rng1 = _atmo_sample_species(natm.species, r, t, v, m, rng)
        ν_tot = _sum_species_rates(sampled)
        ν_tot <= zero(T) && return v, rng1, Int32(0), state, zero(T)

        P_coll = -expm1(-ν_tot * dt_T)
        u, rng2 = _rand_open(T, rng1)
        u < P_coll || return v, rng2, Int32(0), state, zero(T)

        r_target = (u / P_coll) * ν_tot
        v_new, rng_out, state_next = _atmo_select_and_scatter(
            natm.species, sampled, r_target, zero(T), v, m, rng2, state,
            r, t, Int16(1), recorder
        )
        return v_new, rng_out, Int32(1), state_next, zero(T)
    else
        ν_max = T(natm.ν_max)
        (isfinite(ν_max) && ν_max > zero(T)) || error(
            "NeutralAtmosphere null-collision bound ν_max must be positive and finite in trace precision."
        )
        u1, rng = _rand_open(T, rng)
        τ = -log(u1) / ν_max
        τ < dt_T || return v, rng, Int32(0), state, zero(T)

        v_cur = v
        state_cur = state
        n_coll = Int32(0)
        while τ < dt_T
            sampled, rng = _atmo_sample_species(natm.species, r, t, v_cur, m, rng)
            ν_tot = _sum_species_rates(sampled)
            ν_tot > ν_max && error(
                "NeutralAtmosphere sampled total collision rate exceeded ν_max; " *
                    "increase ν_max or use ν_max = nothing."
            )
            u2, rng = _rand_open(T, rng)
            r_target = u2 * ν_max
            if r_target < ν_tot
                v_cur, rng, state_cur = _atmo_select_and_scatter(
                    natm.species, sampled, r_target, zero(T), v_cur, m, rng, state_cur,
                    r, t, Int16(1), recorder
                )
                n_coll += Int32(1)
                if BreakOnChange && state_cur != state
                    return v_cur, rng, n_coll, state_cur, dt_T - τ
                end
            end
            u3, rng = _rand_open(T, rng)
            τ += -log(u3) / ν_max
        end
        return v_cur, rng, n_coll, state_cur, zero(T)
    end
end

@inline function _apply_collision_state(
        v::SVector{3, T}, r, t, dt, p, natm::NeutralAtmosphere, rng::_ParticleRNG, state::Int8,
        recorder::AbstractCollisionRecorder = NoRecorder(),
    ) where {T}
    v_out, rng_out, n_coll, state_out, _ = _apply_atmo_core(
        v, r, t, dt, p, natm, rng, state, Val(false), recorder
    )
    return v_out, rng_out, n_coll, state_out
end

@inline function _apply_collision_step(
        v::SVector{3, T}, r, t, dt, p, model::AbstractCollisionModel, rng::_ParticleRNG,
        state::Int8, recorder::AbstractCollisionRecorder,
    ) where {T}
    v_out, rng_out, n_coll, state_out = _apply_collision_state(
        v, r, t, dt, p, model, rng, state, recorder
    )
    return v_out, rng_out, n_coll, state_out, zero(T)
end

@inline function _apply_collision_step(
        v::SVector{3, T}, r, t, dt, p, mcc::MCCCollision, rng::_ParticleRNG, state::Int8,
        recorder::AbstractCollisionRecorder,
    ) where {T}
    return _apply_mcc_core(v, r, t, dt, p, mcc, rng, state, Val(true), recorder)
end

@inline function _apply_collision_step(
        v::SVector{3, T}, r, t, dt, p, natm::NeutralAtmosphere, rng::_ParticleRNG,
        state::Int8, recorder::AbstractCollisionRecorder,
    ) where {T}
    return _apply_atmo_core(v, r, t, dt, p, natm, rng, state, Val(true), recorder)
end

@inline function _apply_composite_step(
        ::Tuple{}, v::SVector{3, T}, r, t, dt, p, rng::_ParticleRNG, ncoll::Int32,
        state::Int8, ::AbstractCollisionRecorder,
    ) where {T}
    return v, rng, ncoll, state, zero(T)
end
@inline function _apply_composite_step(
        models::Tuple{M, Vararg}, v::SVector{3, T}, r, t, dt, p, rng::_ParticleRNG,
        ncoll::Int32, state::Int8, recorder::AbstractCollisionRecorder,
    ) where {M, T}
    v1, rng1, c1, state1, dt_rem = _apply_collision_step(
        v, r, t, dt, p, models[1], rng, state, recorder
    )
    if state1 != state
        return v1, rng1, ncoll + c1, state1, dt_rem
    end
    return _apply_composite_step(
        Base.tail(models), v1, r, t, dt, p, rng1, ncoll + c1, state1, recorder
    )
end

@inline function _apply_collision_step(
        v::SVector{3, T}, r, t, dt, p, c::CompositeCollision, rng::_ParticleRNG, state::Int8,
        recorder::AbstractCollisionRecorder,
    ) where {T}
    return _apply_composite_step(c.models, v, r, t, dt, p, rng, Int32(0), state, recorder)
end

"""
    ChargeStateCollision(state => model, ...)

Dispatches between per-state [`AbstractCollisionModel`](@ref) entries based on the
particle's integer charge-state multiplier `q_state::Int8` (e.g., `Int8(1) => atm_Hp`
for protons and `Int8(0) => atm_H0` for energetic neutral hydrogen). Unmapped states advance
free of collisions. When using null-collision stepping (`ν_max !== nothing`), state-changing
events re-dispatch over the remaining step interval `dt - τ` with the new state's model.
"""
struct ChargeStateCollision{N, M <: Tuple} <: AbstractCollisionModel
    states::NTuple{N, Int8}
    models::M
end

function ChargeStateCollision(pairs::Pair{<:Integer, <:AbstractCollisionModel}...)
    !isempty(pairs) ||
        throw(ArgumentError("ChargeStateCollision requires at least one state => model pair."))
    st = ntuple(i -> Int8(first(pairs[i])), length(pairs))
    allunique(st) ||
        throw(ArgumentError("ChargeStateCollision charge states must be unique."))
    mods = ntuple(i -> last(pairs[i]), length(pairs))
    return ChargeStateCollision{length(pairs), typeof(mods)}(st, mods)
end

function Adapt.adapt_structure(to, cs::ChargeStateCollision)
    return ChargeStateCollision(cs.states, map(m -> Adapt.adapt(to, m), cs.models))
end

@inline function _apply_charge_state_step(
        ::Tuple{}, ::Tuple{}, v::SVector{3, T}, r, t, dt, p, rng::_ParticleRNG, state::Int8,
        ::AbstractCollisionRecorder,
    ) where {T}
    return v, rng, Int32(0), state, zero(T)
end

@inline function _apply_charge_state_step(
        states::Tuple{Int8, Vararg}, models::Tuple{M, Vararg},
        v::SVector{3, T}, r, t, dt, p, rng::_ParticleRNG, state::Int8,
        recorder::AbstractCollisionRecorder,
    ) where {M, T}
    if state == states[1]
        return _apply_collision_step(v, r, t, dt, p, models[1], rng, state, recorder)
    end
    return _apply_charge_state_step(
        Base.tail(states), Base.tail(models), v, r, t, dt, p, rng, state, recorder
    )
end

@inline function _apply_collision_state(
        v::SVector{3, T}, r, t, dt, p, cs::ChargeStateCollision, rng::_ParticleRNG, state::Int8,
        recorder::AbstractCollisionRecorder = NoRecorder(),
    ) where {T}
    v_cur = v
    state_cur = state
    n_tot = Int32(0)
    dt_rem = T(dt)
    while dt_rem > zero(T)
        v_cur, rng, n_step, state_next, dt_next = _apply_charge_state_step(
            cs.states, cs.models, v_cur, r, t, dt_rem, p, rng, state_cur, recorder
        )
        n_tot += n_step
        state_cur = state_next
        dt_rem = dt_next
    end
    return v_cur, rng, n_tot, state_cur
end

# Allocation-free local collision rate estimator for adaptive OpticalDepthBoris stepping.
@inline _estimate_collision_rate(
    v::SVector{3, T}, r, t, p, ::NoCollision, ::Int8
) where {T} = zero(T)

@inline _estimate_collision_rate(
    v::SVector{3, T}, r, t, p, c::LangevinCollision, ::Int8
) where {T} = max(zero(T), T(_eval_scalar(c.ν, r, t)))

@inline function _estimate_collision_rate(
        v::SVector{3, T}, r, t, p, c::CoulombCollision, state::Int8
    ) where {T}
    state == Int8(0) && return zero(T)
    bg = c.background
    n_b = T(_eval_scalar(bg.n, r, t))
    n_b <= zero(T) && return zero(T)
    m = _particle_mass(p, T)
    q2m = T(state) * T(p.q2m)
    return _coulomb_local_state(v, r, t, m, q2m, bg, n_b).ν_est
end

@inline function _estimate_collision_rate(
        v::SVector{3, T}, r, t, p, mcc::MCCCollision, ::Int8
    ) where {T}
    bg = mcc.background
    loc = _neutral_local_state(bg, r, t)
    n_n = _local_neutral_n(loc)
    n_n <= zero(T) && return zero(T)
    m = _particle_mass(p, T)
    m_n = _neutral_mass(bg, T)
    μ = _reduced_mass(m, m_n)
    u_n = SVector{3, T}(_local_neutral_u(loc))
    vth_n = _local_neutral_vth_rms(T, bg, loc, m_n)
    w0 = v - u_n
    g_eff = hypot(hypot(w0[1], w0[2], w0[3]), vth_n)
    E_cm = T(0.5) * μ * (g_eff * g_eff)
    return _mcc_total_rate(mcc.channels, n_n, g_eff, E_cm)
end

@inline _estimate_tuple_rate(
    ::Tuple{}, v::SVector{3, T}, r, t, p, state::Int8
) where {T} = zero(T)
@inline function _estimate_tuple_rate(
        models::Tuple{M, Vararg}, v::SVector{3, T}, r, t, p, state::Int8
    ) where {M, T}
    return _estimate_collision_rate(v, r, t, p, models[1], state) +
        _estimate_tuple_rate(Base.tail(models), v, r, t, p, state)
end

@inline function _estimate_collision_rate(
        v::SVector{3, T}, r, t, p, natm::NeutralAtmosphere, state::Int8
    ) where {T}
    return _estimate_tuple_rate(natm.species, v, r, t, p, state)
end

@inline function _estimate_collision_rate(
        v::SVector{3, T}, r, t, p, c::CompositeCollision, state::Int8
    ) where {T}
    return _estimate_tuple_rate(c.models, v, r, t, p, state)
end

@inline _estimate_charge_state_rate(
    ::Tuple{}, ::Tuple{}, v::SVector{3, T}, r, t, p, state::Int8
) where {T} = zero(T)
@inline function _estimate_charge_state_rate(
        states::Tuple{Int8, Vararg}, models::Tuple{M, Vararg},
        v::SVector{3, T}, r, t, p, state::Int8
    ) where {M, T}
    if state == states[1]
        return _estimate_collision_rate(v, r, t, p, models[1], state)
    end
    return _estimate_charge_state_rate(
        Base.tail(states), Base.tail(models), v, r, t, p, state
    )
end

@inline function _estimate_collision_rate(
        v::SVector{3, T}, r, t, p, cs::ChargeStateCollision, state::Int8
    ) where {T}
    return _estimate_charge_state_rate(cs.states, cs.models, v, r, t, p, state)
end

# Compile-time charge-state trait so fixed-charge models incur zero overhead.
@inline _channel_changes_state(::Type) = false
@inline _channel_changes_state(::Type{<:ElectronCaptureCollision}) = true
@inline _channel_changes_state(::Type{<:ElectronStrippingCollision}) = true

@generated function _tuple_channel_changes_state(::Type{CH}) where {CH <: Tuple}
    res = any(_channel_changes_state, fieldtypes(CH))
    return :($res)
end

@generated function _tuple_has_charge_states(::Type{T}) where {T <: Tuple}
    res = any(_has_charge_states, fieldtypes(T))
    return :($res)
end

@inline _has_charge_states(::Type) = false
@inline _has_charge_states(::Type{<:ChargeStateCollision}) = true
@inline _has_charge_states(::Type{MCCCollision{BG, CH, NM}}) where {BG, CH, NM} =
    _tuple_channel_changes_state(CH)
@inline _has_charge_states(::Type{NeutralAtmosphere{S, NM}}) where {S, NM} =
    _tuple_has_charge_states(S)
@inline _has_charge_states(::Type{CompositeCollision{C}}) where {C} =
    _tuple_has_charge_states(C)

# --- Spontaneous State Transitions (e.g., Photoionization) ---

"""
    SpontaneousTransition(rate; new_state = Int8(1), kind = REACTION_OTHER, ν_max = nothing)

Position- and/or time-dependent stochastic charge-state transition operator with local
transition rate `rate` [s⁻¹] (constant, `AbstractField`, or callable `(r)` / `(r, t)`),
preserving particle velocity while switching `q_state` to `new_state`. Particles already in
`new_state` are left unchanged.
"""
struct SpontaneousTransition{R, NM <: Union{Nothing, AbstractFloat}} <: AbstractCollisionModel
    rate::R
    new_state::Int8
    kind::ReactionKind
    ν_max::NM
end

function SpontaneousTransition(
        rate;
        new_state::Integer = Int8(1),
        kind::ReactionKind = REACTION_OTHER,
        ν_max::Union{Nothing, Real} = nothing,
    )
    rate_f = _prepare_scalar_field(rate)
    rate_f isa Real && rate_f < 0 &&
        throw(ArgumentError("Transition rate must be non-negative; got $rate_f."))
    ν_max_val = if ν_max === nothing
        nothing
    else
        (isfinite(ν_max) && ν_max > 0) ||
            throw(ArgumentError("Null-collision bound `ν_max` must be positive and finite."))
        float(ν_max)
    end
    return SpontaneousTransition{typeof(rate_f), typeof(ν_max_val)}(
        rate_f, Int8(new_state), kind, ν_max_val
    )
end

function Adapt.adapt_structure(to, st::SpontaneousTransition)
    return SpontaneousTransition(
        Adapt.adapt(to, st.rate), st.new_state, st.kind, st.ν_max
    )
end

@inline function _apply_transition_core(
        v::SVector{3, T}, r, t, dt, p, st::SpontaneousTransition, rng::_ParticleRNG,
        state::Int8, ::Val{BreakOnChange}, recorder::AbstractCollisionRecorder = NoRecorder(),
    ) where {T, BreakOnChange}
    state == st.new_state && return v, rng, Int32(0), state, zero(T)
    dt_T = T(dt)
    if st.ν_max === nothing
        ν = max(zero(T), T(_eval_scalar(st.rate, r, t)))
        ν <= zero(T) && return v, rng, Int32(0), state, zero(T)
        P = -expm1(-ν * dt_T)
        u, rng_next = _rand_open(T, rng)
        u < P || return v, rng_next, Int32(0), state, zero(T)
        if !(recorder isa NoRecorder)
            _record_event!(
                recorder, t, SVector{3, T}(r[1], r[2], r[3]), v, v,
                zero(T), zero(T), st.kind, Int16(0), Int16(1), state, st.new_state
            )
        end
        return v, rng_next, Int32(1), st.new_state, zero(T)
    else
        ν_max = T(st.ν_max)
        (isfinite(ν_max) && ν_max > zero(T)) || error(
            "SpontaneousTransition null-collision bound ν_max must be positive and finite in trace precision."
        )
        u1, rng = _rand_open(T, rng)
        τ = -log(u1) / ν_max
        τ < dt_T || return v, rng, Int32(0), state, zero(T)

        ν = max(zero(T), T(_eval_scalar(st.rate, r, t)))
        ν <= zero(T) && return v, rng, Int32(0), state, zero(T)
        ν > ν_max && error(
            "SpontaneousTransition sampled transition rate exceeded ν_max; " *
                "increase ν_max or use ν_max = nothing."
        )
        while τ < dt_T
            u2, rng = _rand_open(T, rng)
            if u2 * ν_max < ν
                if !(recorder isa NoRecorder)
                    _record_event!(
                        recorder, t, SVector{3, T}(r[1], r[2], r[3]), v, v,
                        zero(T), zero(T), st.kind, Int16(0), Int16(1), state, st.new_state
                    )
                end
                return v, rng, Int32(1), st.new_state, BreakOnChange ? (dt_T - τ) : zero(T)
            end
            u3, rng = _rand_open(T, rng)
            τ += -log(u3) / ν_max
        end
        return v, rng, Int32(0), state, zero(T)
    end
end

@inline function _apply_collision_state(
        v::SVector{3, T}, r, t, dt, p, st::SpontaneousTransition, rng::_ParticleRNG,
        state::Int8, recorder::AbstractCollisionRecorder = NoRecorder(),
    ) where {T}
    v_out, rng_out, n_coll, state_out, _ = _apply_transition_core(
        v, r, t, dt, p, st, rng, state, Val(false), recorder
    )
    return v_out, rng_out, n_coll, state_out
end

@inline function _apply_collision_step(
        v::SVector{3, T}, r, t, dt, p, st::SpontaneousTransition, rng::_ParticleRNG,
        state::Int8, recorder::AbstractCollisionRecorder,
    ) where {T}
    return _apply_transition_core(v, r, t, dt, p, st, rng, state, Val(true), recorder)
end

@inline function _estimate_collision_rate(
        v::SVector{3, T}, r, t, p, st::SpontaneousTransition, state::Int8
    ) where {T}
    state == st.new_state && return zero(T)
    return max(zero(T), T(_eval_scalar(st.rate, r, t)))
end

@inline _has_charge_states(::Type{<:SpontaneousTransition}) = true

struct _ScaledRate{T <: AbstractFloat, F}
    scale::T
    field::F
end

@inline _prepare_scalar_field(sr::_ScaledRate) = sr

@inline function (sr::_ScaledRate)(r, t)
    att = max(zero(sr.scale), oftype(sr.scale, _eval_scalar(sr.field, r, t)))
    return sr.scale * att
end

function Adapt.adapt_structure(to, sr::_ScaledRate)
    return _ScaledRate(sr.scale, Adapt.adapt(to, sr.field))
end

"""
    PhotoionizationTransition(ν_photo; new_state = Int8(1), ν_max = nothing)
    PhotoionizationTransition(ν_photo, attenuation; new_state = Int8(1), ν_max = nothing)

Photoionization transition operator switching a particle's charge state to `new_state`
(default `Int8(1)`) at rate `ν_photo * attenuation(r, t)` [s⁻¹] while preserving its
velocity and logging `REACTION_PHOTOIONIZATION` ([`ReactionKind`](@ref)) events. `attenuation` may be a
scalar, callable `(r)` / `(r, t)`, `AbstractField`, or (with `Exosphere.jl` loaded) an
`Exosphere.AbstractNeutralModel` or `Exosphere.ShadowCylinder`.
"""
function PhotoionizationTransition(
        ν_photo::Real;
        new_state::Integer = Int8(1),
        ν_max::Union{Nothing, Real} = nothing,
    )
    (isfinite(ν_photo) && ν_photo >= 0) || throw(
        ArgumentError("Photoionization frequency `ν_photo` must be non-negative and finite; got $ν_photo.")
    )
    return SpontaneousTransition(
        float(ν_photo); new_state, kind = REACTION_PHOTOIONIZATION, ν_max
    )
end

function PhotoionizationTransition(
        ν_photo::Real, attenuation;
        new_state::Integer = Int8(1),
        ν_max::Union{Nothing, Real} = nothing,
    )
    (isfinite(ν_photo) && ν_photo >= 0) || throw(
        ArgumentError("Photoionization frequency `ν_photo` must be non-negative and finite; got $ν_photo.")
    )
    att_f = _prepare_scalar_field(attenuation)
    rate = _ScaledRate(float(ν_photo), att_f)
    return SpontaneousTransition(
        rate; new_state, kind = REACTION_PHOTOIONIZATION, ν_max
    )
end
