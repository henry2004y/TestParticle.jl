# Device-safe isbits counter-based PRNG and special functions for GPU/CPU collisions.

"""
    _ParticleRNG(key::UInt64, ctr::UInt64)

Immutable `isbits` counter-based PRNG seeded per particle so CPU and GPU kernels produce
bit-reproducible streams independent of thread count or workgroup scheduling.
"""
struct _ParticleRNG
    key::UInt64
    ctr::UInt64
end

@inline function _mix64(x::UInt64)
    z = (x ⊻ (x >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return z ⊻ (z >> 31)
end

@inline function _make_particle_rng(seed::Integer, i::Integer)
    return _ParticleRNG(_rng_seed(seed, i), zero(UInt64))
end

@inline function _next_u64(rng::_ParticleRNG)
    ctr = rng.ctr + one(UInt64)
    u = _mix64(rng.key ⊻ (ctr * 0x9e3779b97f4a7c15))
    return u, _ParticleRNG(rng.key, ctr)
end

@inline function _rand_open(::Type{Float64}, rng::_ParticleRNG)
    u, rng_next = _next_u64(rng)
    # Retain 52 bits with +0.5f64 midpoint so all outcomes remain strictly in (0, 1).
    val = (Float64(u >> 12) + 0.5) * 0x1.0p-52
    return val, rng_next
end

@inline function _rand_open(::Type{Float32}, rng::_ParticleRNG)
    u, rng_next = _next_u64(rng)
    val = (Float32(u >> 41) + 0.5f0) * Float32(0x1.0p-23)
    return val, rng_next
end

@inline function _rand_open(::Type{T}, rng::_ParticleRNG) where {T <: AbstractFloat}
    val, rng_next = _rand_open(Float64, rng)
    return T(val), rng_next
end

@inline function _randn2(::Type{T}, rng::_ParticleRNG) where {T <: AbstractFloat}
    u1, rng1 = _rand_open(T, rng)
    u2, rng2 = _rand_open(T, rng1)
    r = sqrt(-T(2) * log(u1))
    s, c = sincos(T(2) * T(π) * u2)
    return r * c, r * s, rng2
end

@inline function _randn3(::Type{T}, rng::_ParticleRNG) where {T <: AbstractFloat}
    z1, z2, rng1 = _randn2(T, rng)
    z3, _, rng2 = _randn2(T, rng1)
    return SVector{3, T}(z1, z2, z3), rng2
end

@inline function _sample_unit_sphere(::Type{T}, rng::_ParticleRNG) where {T <: AbstractFloat}
    u1, rng1 = _rand_open(T, rng)
    u2, rng2 = _rand_open(T, rng1)
    cosθ = one(T) - T(2) * u1
    sinθ = sqrt(max(zero(T), muladd(-cosθ, cosθ, one(T))))
    sϕ, cϕ = sincos(T(2) * T(π) * u2)
    return SVector{3, T}(sinθ * cϕ, sinθ * sϕ, cosθ), rng2
end

# --- Pure-Julia GPU-safe error & Chandrasekhar functions (no SpecialFunctions dep) ---

@inline function _erfc_cf(x::T) where {T <: AbstractFloat}
    cf = zero(T)
    for k in 32:-1:1
        cf = (T(0.5) * T(k)) / (x + cf)
    end
    return exp(-x * x) / (sqrt(T(π)) * (x + cf))
end

@inline function _erf(x::T) where {T <: AbstractFloat}
    ax = abs(x)
    s = if ax <= T(2.5)
        x2 = ax * ax
        two_x2 = T(2) * x2
        term = ax
        acc = term
        for k in 1:45
            term *= two_x2 / T(2 * k + 1)
            acc += term
            term <= eps(T) * acc && break
        end
        (T(2) / sqrt(T(π))) * exp(-x2) * acc
    elseif ax < T(6.0)
        one(T) - _erfc_cf(ax)
    else
        one(T)
    end
    return x < zero(T) ? -s : s
end

@inline function _chandrasekhar_coeffs(x::T) where {T <: AbstractFloat}
    x2 = x * x
    if x <= T(2.5)
        # Positive-term Taylor series avoids 0/0 cancellation at small x.
        two_x2 = T(2) * x2
        term = inv(T(3))
        S_G = term
        for j in 1:45
            term *= two_x2 / T(2 * j + 3)
            S_G += term
            term <= eps(T) * S_G && break
        end
        pref = (T(2) / sqrt(T(π))) * exp(-x2)
        G_over_x = pref * S_G
        erf_minus_G_over_x = pref * muladd(two_x2 - one(T), S_G, one(T))
        return G_over_x, erf_minus_G_over_x
    elseif x < T(6.0)
        ex = exp(-x2)
        erfc_x = _erfc_cf(x)
        erf_x = one(T) - erfc_x
        g = (erf_x - (T(2) / sqrt(T(π))) * x * ex) / (T(2) * x2)
        inv_x = inv(x)
        return g * inv_x, (erf_x - g) * inv_x
    else
        inv_x = inv(x)
        g = T(0.5) * inv_x * inv_x
        return g * inv_x, (one(T) - g) * inv_x
    end
end
