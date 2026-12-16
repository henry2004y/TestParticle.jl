module BorisPushersCore

const TN_MAG_THRESHOLD = 1.0e-4
const Vec3Tuple = Tuple{Number, Number, Number}

"""
    AbstractVelocityPusher

Abstract supertype for `isbits` velocity-pusher tags dispatched via [`push_velocity`](@ref).
"""
abstract type AbstractVelocityPusher end

"""
    BorisPusher()

Tag for the standard second-order Boris velocity pusher (non-relativistic and relativistic).
"""
struct BorisPusher <: AbstractVelocityPusher end

"""
    VayPusher()

Tag for the relativistic velocity pusher of Vay (2008).
"""
struct VayPusher <: AbstractVelocityPusher end

"""
    HigueraCaryPusher()

Tag for the volume-preserving relativistic velocity pusher of Higuera & Cary (2017).
"""
struct HigueraCaryPusher <: AbstractVelocityPusher end

"""
    MultistepBorisPusher{N}(; n = 1)

Tag for the `n`-subcycle Boris pusher with gyrophase correction order `N` (2, 4, or 6).
"""
struct MultistepBorisPusher{N} <: AbstractVelocityPusher
    n::Int
    function MultistepBorisPusher{N}(n::Int) where {N}
        N in (2, 4, 6) ||
            throw(ArgumentError("Multistep Boris order N must be 2, 4, or 6; got $N."))
        n >= 1 || throw(ArgumentError("Subcycle count n must be >= 1; got $n."))
        return new{N}(n)
    end
end
MultistepBorisPusher{N}(; n::Int = 1) where {N} = MultistepBorisPusher{N}(n)

@noinline _throw_len3(n::Int) =
    throw(DimensionMismatch("expected a 3-component vector, got length $n."))

@inline _eltype3(::NTuple{3, T}) where {T <: Number} = T
@inline _eltype3(
    ::Tuple{T1, T2, T3}
) where {T1 <: Number, T2 <: Number, T3 <: Number} = promote_type(T1, T2, T3)
@inline _eltype3(v::AbstractVector) = eltype(v)

@inline function _to_tuple3(v::Vec3Tuple, ::Type{T}) where {T}
    return (T(v[1]), T(v[2]), T(v[3]))
end

@inline function _to_tuple3(v::AbstractVector, ::Type{T}) where {T}
    length(v) == 3 || _throw_len3(length(v))
    return @inbounds (T(v[1]), T(v[2]), T(v[3]))
end

@inline _wrap3(::Vec3Tuple, res::NTuple{3, T}) where {T} = res
@inline _wrap3(::AbstractVector, res::NTuple{3, T}) where {T} = T[res[1], res[2], res[3]]

@inline _abs2_3((a1, a2, a3)) = (a1 * a1 + a2 * a2) + a3 * a3
@inline _dot3((a1, a2, a3), (b1, b2, b3)) = muladd(a3, b3, muladd(a2, b2, a1 * b1))
@inline function _cross3((a1, a2, a3), (b1, b2, b3))
    return (
        muladd(a2, b3, -(a3 * b2)),
        muladd(a3, b1, -(a1 * b3)),
        muladd(a1, b2, -(a2 * b1)),
    )
end
@inline _add3((a1, a2, a3), (b1, b2, b3)) = (a1 + b1, a2 + b2, a3 + b3)
@inline _scale3(s, (a1, a2, a3)) = (s * a1, s * a2, s * a3)
@inline function _fma3(s, (a1, a2, a3), (b1, b2, b3))
    return (muladd(s, a1, b1), muladd(s, a2, b2), muladd(s, a3, b3))
end
@inline function _cross_add3((u1, u2, u3), (a1, a2, a3), (b1, b2, b3))
    return (
        u1 + muladd(a2, b3, -(a3 * b2)),
        u2 + muladd(a3, b1, -(a1 * b3)),
        u3 + muladd(a1, b2, -(a2 * b1)),
    )
end

@inline function _boris_rotate_tup(um::NTuple{3, T}, t::NTuple{3, T}) where {T}
    s = _scale3(T(2) / (one(T) + _abs2_3(t)), t)
    up = _cross_add3(um, um, t)
    return _cross_add3(um, up, s)
end

"""
    boris_rotate(u⁻, t_rotate)

Apply the Boris magnetic rotation `u⁺ = u⁻ + (u⁻ + u⁻ × t) × 2t / (1 + |t|²)`.
"""
@inline function boris_rotate(u⁻, t_rotate)
    T = float(promote_type(_eltype3(u⁻), _eltype3(t_rotate)))
    return _wrap3(u⁻, _boris_rotate_tup(_to_tuple3(u⁻, T), _to_tuple3(t_rotate, T)))
end

"""
    lorentz_factor(u, inv_c2)

Compute the Lorentz factor `γ = sqrt(1 + |u|² * inv_c2)` from proper velocity `u = γv`.
"""
@inline function lorentz_factor(u, inv_c2::Number)
    T = float(promote_type(_eltype3(u), typeof(inv_c2)))
    ut = _to_tuple3(u, T)
    return sqrt(muladd(_abs2_3(ut), T(inv_c2), one(T)))
end

@inline function _quadratic_gamma(σ, τ2_plus_ustar2)
    T = promote_type(typeof(σ), typeof(τ2_plus_ustar2))
    d = sqrt(muladd(σ, σ, 4 * τ2_plus_ustar2))
    # Rationalized branch avoids catastrophic cancellation when σ < 0 (large B * dt).
    # Explicit `if` prevents evaluating `0 / 0` in the unselected branch when B = 0.
    γ2 = if σ >= 0
        T(0.5) * (σ + d)
    else
        2 * τ2_plus_ustar2 / (d - σ)
    end
    return sqrt(γ2)
end

"""
    update_velocity_boris(v, E, B, qdt2m)
    update_velocity_boris(u, E, B, qdt2m, inv_c2)

Single-step Boris velocity update given field values `(E, B)` and half-step factor
`qdt2m = (q / m) * (dt / 2)`.

The 4-argument method advances non-relativistic velocity `v`. The 5-argument method
advances relativistic proper velocity `u = γv` using `inv_c2 = 1 / c^2`.
"""
@inline function update_velocity_boris(v, E, B, qdt2m::Number)
    T = float(promote_type(_eltype3(v), _eltype3(E), _eltype3(B), typeof(qdt2m)))
    vt = _to_tuple3(v, T)
    Et = _to_tuple3(E, T)
    Bt = _to_tuple3(B, T)
    q = T(qdt2m)
    qE2m = _scale3(q, Et)
    rot = _boris_rotate_tup(_add3(vt, qE2m), _scale3(q, Bt))
    return _wrap3(v, _add3(rot, qE2m))
end

@inline function update_velocity_boris(u, E, B, qdt2m::Number, inv_c2::Number)
    T = float(
        promote_type(
            _eltype3(u), _eltype3(E), _eltype3(B), typeof(qdt2m), typeof(inv_c2)
        )
    )
    ut = _to_tuple3(u, T)
    Et = _to_tuple3(E, T)
    Bt = _to_tuple3(B, T)
    q = T(qdt2m)
    ic2 = T(inv_c2)
    qE2m = _scale3(q, Et)
    um = _add3(ut, qE2m)
    γ⁻ = sqrt(muladd(_abs2_3(um), ic2, one(T)))
    rot = _boris_rotate_tup(um, _scale3(q / γ⁻, Bt))
    return _wrap3(u, _add3(rot, qE2m))
end

"""
    update_velocity_boris_kick(v, kick, B, qdt2m)
    update_velocity_boris_kick(u, kick, B, qdt2m, inv_c2)

Boris velocity update using a precomputed half-step impulse `kick`.
"""
@inline function update_velocity_boris_kick(v, kick, B, qdt2m::Number)
    T = float(promote_type(_eltype3(v), _eltype3(kick), _eltype3(B), typeof(qdt2m)))
    vt = _to_tuple3(v, T)
    kt = _to_tuple3(kick, T)
    Bt = _to_tuple3(B, T)
    rot = _boris_rotate_tup(_add3(vt, kt), _scale3(T(qdt2m), Bt))
    return _wrap3(v, _add3(rot, kt))
end

@inline function update_velocity_boris_kick(u, kick, B, qdt2m::Number, inv_c2::Number)
    T = float(
        promote_type(
            _eltype3(u), _eltype3(kick), _eltype3(B), typeof(qdt2m), typeof(inv_c2)
        )
    )
    ut = _to_tuple3(u, T)
    kt = _to_tuple3(kick, T)
    Bt = _to_tuple3(B, T)
    q = T(qdt2m)
    ic2 = T(inv_c2)
    um = _add3(ut, kt)
    γ⁻ = sqrt(muladd(_abs2_3(um), ic2, one(T)))
    rot = _boris_rotate_tup(um, _scale3(q / γ⁻, Bt))
    return _wrap3(u, _add3(rot, kt))
end

@inline function _vay_core(
        ut::NTuple{3, T}, kick2::NTuple{3, T}, Bt::NTuple{3, T}, q::T, ic2::T
    ) where {T}
    γ = sqrt(muladd(_abs2_3(ut), ic2, one(T)))
    v = _scale3(inv(γ), ut)
    τ = _scale3(q, Bt)
    u′ = _cross_add3(_add3(ut, kick2), v, τ)
    τ2 = _abs2_3(τ)
    udot = _dot3(u′, τ)
    u_star2 = (udot * udot) * ic2
    σ = muladd(_abs2_3(u′), ic2, one(T)) - τ2
    γ_new = _quadratic_gamma(σ, τ2 + u_star2)
    t_vec = _scale3(inv(γ_new), τ)
    s = inv(one(T) + _abs2_3(t_vec))
    t_dot = _dot3(u′, t_vec)
    vec_sum = _cross_add3(_fma3(t_dot, t_vec, u′), u′, t_vec)
    return _scale3(s, vec_sum)
end

"""
    update_velocity_vay(u, E, B, qdt2m, inv_c2)

Relativistic Vay (2008) velocity update for proper velocity `u = γv`, given `(E, B)`,
`qdt2m = (q / m) * (dt / 2)`, and `inv_c2 = 1 / c^2`.
"""
@inline function update_velocity_vay(u, E, B, qdt2m::Number, inv_c2::Number)
    T = float(
        promote_type(
            _eltype3(u), _eltype3(E), _eltype3(B), typeof(qdt2m), typeof(inv_c2)
        )
    )
    ut = _to_tuple3(u, T)
    Et = _to_tuple3(E, T)
    Bt = _to_tuple3(B, T)
    q = T(qdt2m)
    return _wrap3(u, _vay_core(ut, _scale3(2 * q, Et), Bt, q, T(inv_c2)))
end

"""
    update_velocity_vay_kick(u, kick, B, qdt2m, inv_c2)

Relativistic Vay (2008) velocity update using a precomputed half-step impulse `kick`.
"""
@inline function update_velocity_vay_kick(u, kick, B, qdt2m::Number, inv_c2::Number)
    T = float(
        promote_type(
            _eltype3(u), _eltype3(kick), _eltype3(B), typeof(qdt2m), typeof(inv_c2)
        )
    )
    ut = _to_tuple3(u, T)
    kt = _to_tuple3(kick, T)
    Bt = _to_tuple3(B, T)
    return _wrap3(u, _vay_core(ut, _scale3(T(2), kt), Bt, T(qdt2m), T(inv_c2)))
end

@inline function _hc_core(
        ut::NTuple{3, T}, kick::NTuple{3, T}, Bt::NTuple{3, T}, q::T, ic2::T
    ) where {T}
    u⁻ = _add3(ut, kick)
    τ = _scale3(q, Bt)
    τ2 = _abs2_3(τ)
    udot = _dot3(u⁻, τ)
    u_star2 = (udot * udot) * ic2
    σ = muladd(_abs2_3(u⁻), ic2, one(T)) - τ2
    γ_hc = _quadratic_gamma(σ, τ2 + u_star2)
    return _add3(_boris_rotate_tup(u⁻, _scale3(inv(γ_hc), τ)), kick)
end

"""
    update_velocity_higuera_cary(u, E, B, qdt2m, inv_c2)

Relativistic Higuera–Cary (2017) velocity update for proper velocity `u = γv`, given
`(E, B)`, `qdt2m = (q / m) * (dt / 2)`, and `inv_c2 = 1 / c^2`.
"""
@inline function update_velocity_higuera_cary(u, E, B, qdt2m::Number, inv_c2::Number)
    T = float(
        promote_type(
            _eltype3(u), _eltype3(E), _eltype3(B), typeof(qdt2m), typeof(inv_c2)
        )
    )
    ut = _to_tuple3(u, T)
    Et = _to_tuple3(E, T)
    Bt = _to_tuple3(B, T)
    q = T(qdt2m)
    return _wrap3(u, _hc_core(ut, _scale3(q, Et), Bt, q, T(inv_c2)))
end

"""
    update_velocity_higuera_cary_kick(u, kick, B, qdt2m, inv_c2)

Relativistic Higuera–Cary (2017) velocity update using a precomputed half-step impulse
`kick`.
"""
@inline function update_velocity_higuera_cary_kick(
        u, kick, B, qdt2m::Number, inv_c2::Number
    )
    T = float(
        promote_type(
            _eltype3(u), _eltype3(kick), _eltype3(B), typeof(qdt2m), typeof(inv_c2)
        )
    )
    ut = _to_tuple3(u, T)
    kt = _to_tuple3(kick, T)
    Bt = _to_tuple3(B, T)
    return _wrap3(u, _hc_core(ut, kt, Bt, T(qdt2m), T(inv_c2)))
end

@inline function _hyper_boris_factors(::Type{T}, t_mag2, ::Val{N}) where {T, N}
    if N == 4
        return muladd(t_mag2, inv(T(3)), one(T)), -inv(T(3))
    elseif N == 6
        f6 = muladd(t_mag2, muladd(T(2) / T(15), t_mag2, inv(T(3))), one(T))
        e6 = muladd(-T(2) / T(15), t_mag2, -inv(T(3)))
        return f6, e6
    else
        return one(T), zero(T)
    end
end

@inline function _multistep_rotation_coeffs(t_n::NTuple{3, T}, n::Int) where {T}
    t_n_mag2 = _abs2_3(t_n)
    if t_n_mag2 < T(TN_MAG_THRESHOLD)^2
        n_f = T(n)
        n2 = n_f * n_f
        c_n1 = muladd(-2 * n2, t_n_mag2, one(T))
        n_term1 = 2 * n_f
        n_term3 = 4 * n2 * n_f
        c_n6 = (n_term1 + n_term3) / T(3)
        c_n2 = muladd(-c_n6, t_n_mag2, n_term1)
        c_n3 = muladd(-((4 * n2 + 2 * n2 * n2) / T(3)), t_n_mag2, 2 * n2)
    else
        t_n_mag = sqrt(t_n_mag2)
        alpha_n = atan(t_n_mag)
        n_alpha_n = T(n) * alpha_n
        sin_n_alpha, cos_n_alpha = sincos(n_alpha_n)
        sin_2n_alpha = 2 * sin_n_alpha * cos_n_alpha
        cos_2n_alpha = muladd(-sin_n_alpha, sin_n_alpha, cos_n_alpha * cos_n_alpha)

        c_n1 = cos_2n_alpha
        c_n2 = sin_2n_alpha / t_n_mag
        c_n3 = 2 * sin_n_alpha * sin_n_alpha / t_n_mag2
        c_n6 = (T(2 * n) - c_n2) / t_n_mag2
    end
    return c_n1, c_n2, c_n3, c_n6
end

@inline function _multistep_nonrel_core(
        vt::NTuple{3, T}, e_in::NTuple{3, T}, t_in::NTuple{3, T}, n::Int, ::Val{N}
    ) where {T, N}
    t_n = t_in
    e_n = e_in
    if N != 2
        f_N, e_corr_factor = _hyper_boris_factors(T, _abs2_3(t_n), Val{N}())
        e_dot_t = _dot3(e_n, t_n)
        e_n = _fma3(e_corr_factor * e_dot_t, t_n, _scale3(f_N, e_n))
        t_n = _scale3(f_N, t_n)
    end
    c_n1, c_n2, c_n3, c_n6 = _multistep_rotation_coeffs(t_n, n)
    v_dot_t = _dot3(vt, t_n)
    e_dot_t = _dot3(e_n, t_n)
    v_cross_t = _cross3(vt, t_n)
    e_cross_t = _cross3(e_n, t_n)
    t_coeff = muladd(c_n3, v_dot_t, c_n6 * e_dot_t)
    res = _fma3(c_n1, vt, _scale3(c_n2, _add3(v_cross_t, e_n)))
    res = _fma3(c_n3, e_cross_t, res)
    return _fma3(t_coeff, t_n, res)
end

@inline function _multistep_rel_core(
        ut::NTuple{3, T}, kick::NTuple{3, T}, Bt::NTuple{3, T},
        q::T, ic2::T, n::Int, ::Val{N}
    ) where {T, N}
    u⁻ = _add3(ut, kick)
    γ⁻ = sqrt(muladd(_abs2_3(u⁻), ic2, one(T)))
    t_n = _scale3(q / (T(n) * γ⁻), Bt)
    if N != 2
        f_N, _ = _hyper_boris_factors(T, _abs2_3(t_n), Val{N}())
        t_n = _scale3(f_N, t_n)
    end
    c_n1, c_n2, c_n3, _ = _multistep_rotation_coeffs(t_n, n)
    u⁺ = _fma3(c_n1, u⁻, _scale3(c_n2, _cross3(u⁻, t_n)))
    u⁺ = _fma3(c_n3 * _dot3(u⁻, t_n), t_n, u⁺)
    return _add3(u⁺, kick)
end

"""
    update_velocity_multistep(v, E, B, qdt2m, n, [::Val{N} = Val(2)])
    update_velocity_multistep(u, E, B, qdt2m, inv_c2, n, [::Val{N} = Val(2)])

Subcycled Boris and Hyper-Boris (`N = 2, 4, 6`) velocity update with `n` sub-rotations
given field values `(E, B)` and `qdt2m = (q / m) * (dt / 2)`.
"""
@inline function update_velocity_multistep(
        v, E, B, qdt2m::Number, n::Int, ::Val{N} = Val(2)
    ) where {N}
    T = float(promote_type(_eltype3(v), _eltype3(E), _eltype3(B), typeof(qdt2m)))
    vt = _to_tuple3(v, T)
    Et = _to_tuple3(E, T)
    Bt = _to_tuple3(B, T)
    factor = T(qdt2m) / T(n)
    return _wrap3(
        v, _multistep_nonrel_core(vt, _scale3(factor, Et), _scale3(factor, Bt), n, Val{N}())
    )
end

@inline function update_velocity_multistep(
        u, E, B, qdt2m::Number, inv_c2::Number, n::Int, ::Val{N} = Val(2)
    ) where {N}
    T = float(
        promote_type(
            _eltype3(u), _eltype3(E), _eltype3(B), typeof(qdt2m), typeof(inv_c2)
        )
    )
    ut = _to_tuple3(u, T)
    Et = _to_tuple3(E, T)
    Bt = _to_tuple3(B, T)
    q = T(qdt2m)
    return _wrap3(
        u, _multistep_rel_core(ut, _scale3(q, Et), Bt, q, T(inv_c2), n, Val{N}())
    )
end

"""
    update_velocity_multistep_kick(v, kick, B, qdt2m, n, [::Val{N} = Val(2)])
    update_velocity_multistep_kick(u, kick, B, qdt2m, inv_c2, n, [::Val{N} = Val(2)])

Subcycled Boris / Hyper-Boris velocity update using a precomputed half-step impulse `kick`.
"""
@inline function update_velocity_multistep_kick(
        v, kick, B, qdt2m::Number, n::Int, ::Val{N} = Val(2)
    ) where {N}
    T = float(promote_type(_eltype3(v), _eltype3(kick), _eltype3(B), typeof(qdt2m)))
    vt = _to_tuple3(v, T)
    kt = _to_tuple3(kick, T)
    Bt = _to_tuple3(B, T)
    e_n = _scale3(inv(T(n)), kt)
    t_n = _scale3(T(qdt2m) / T(n), Bt)
    return _wrap3(v, _multistep_nonrel_core(vt, e_n, t_n, n, Val{N}()))
end

@inline function update_velocity_multistep_kick(
        u, kick, B, qdt2m::Number, inv_c2::Number, n::Int, ::Val{N} = Val(2)
    ) where {N}
    T = float(
        promote_type(
            _eltype3(u), _eltype3(kick), _eltype3(B), typeof(qdt2m), typeof(inv_c2)
        )
    )
    ut = _to_tuple3(u, T)
    kt = _to_tuple3(kick, T)
    Bt = _to_tuple3(B, T)
    return _wrap3(u, _multistep_rel_core(ut, kt, Bt, T(qdt2m), T(inv_c2), n, Val{N}()))
end

"""
    push_velocity(pusher::AbstractVelocityPusher, v, E, B, qdt2m)
    push_velocity(pusher::AbstractVelocityPusher, u, E, B, qdt2m, inv_c2)

Dispatch a local-field velocity update by [`AbstractVelocityPusher`](@ref) tag.
"""
@inline push_velocity(::BorisPusher, v, E, B, qdt2m::Number) =
    update_velocity_boris(v, E, B, qdt2m)
@inline push_velocity(::BorisPusher, u, E, B, qdt2m::Number, inv_c2::Number) =
    update_velocity_boris(u, E, B, qdt2m, inv_c2)
@inline push_velocity(::VayPusher, u, E, B, qdt2m::Number, inv_c2::Number) =
    update_velocity_vay(u, E, B, qdt2m, inv_c2)
@inline push_velocity(::HigueraCaryPusher, u, E, B, qdt2m::Number, inv_c2::Number) =
    update_velocity_higuera_cary(u, E, B, qdt2m, inv_c2)
@inline push_velocity(
    pusher::MultistepBorisPusher{N}, v, E, B, qdt2m::Number
) where {N} = update_velocity_multistep(v, E, B, qdt2m, pusher.n, Val{N}())
@inline push_velocity(
    pusher::MultistepBorisPusher{N}, u, E, B, qdt2m::Number, inv_c2::Number
) where {N} = update_velocity_multistep(u, E, B, qdt2m, inv_c2, pusher.n, Val{N}())

export BorisPusher, VayPusher, HigueraCaryPusher, MultistepBorisPusher
export push_velocity
export update_velocity_boris, update_velocity_vay, update_velocity_higuera_cary,
    update_velocity_multistep

public AbstractVelocityPusher, boris_rotate, lorentz_factor
public update_velocity_boris_kick, update_velocity_vay_kick,
    update_velocity_higuera_cary_kick, update_velocity_multistep_kick

end
