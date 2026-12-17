# Background medium descriptors (plasma & neutral gas) for collisions.

_prepare_scalar_field(x::Real) = float(x)
_prepare_scalar_field(f::AbstractField) = f
function _prepare_scalar_field(f)
    f isa AbstractArray && throw(
        ArgumentError("Array fields require build_interpolator(A, grids; bc).")
    )
    return Field(f)
end

_prepare_vec_field(u::ZeroField) = u
_prepare_vec_field(::Nothing) = ZeroField()
_prepare_vec_field(u::SVector{3}) = SVector{3, float(eltype(u))}(u)
_prepare_vec_field(u::AbstractField) = u
function _prepare_vec_field(u::NTuple{3, Real})
    T = float(promote_type(typeof(u[1]), typeof(u[2]), typeof(u[3])))
    return SVector{3, T}(u[1], u[2], u[3])
end
function _prepare_vec_field(u::AbstractVector)
    length(u) == 3 ||
        throw(ArgumentError("Bulk flow velocity must have 3 components; got $(length(u))."))
    T = float(eltype(u))
    return SVector{3, T}(u[1], u[2], u[3])
end
function _prepare_vec_field(f)
    f isa AbstractArray && throw(
        ArgumentError("Array fields require build_interpolator(A, grids; bc).")
    )
    return Field(f)
end

@inline _eval_scalar(x::Real, r, t) = x
@inline _eval_scalar(f, r, t) = f(r, t)

@inline _eval_vec(::ZeroField, r::SVector{3, T}, t) where {T} = zero(SVector{3, T})
@inline _eval_vec(u::SVector{3}, r, t) = u
@inline _eval_vec(f, r, t) = SVector{3}(f(r, t))

"""
    BackgroundPlasma(species, n, T; u = ZeroField(), coulomb_log = 15.0, kB = KB_SI, eps0 = EPS0_SI)
    BackgroundPlasma(; species = Proton, q = nothing, m = nothing, n, T, u = ZeroField(), coulomb_log = 15.0, kB = KB_SI, eps0 = EPS0_SI)

Prescribed background plasma species with charge `q`, mass `m`, number density `n` [m⁻³],
temperature `T` [K], bulk drift velocity `u` [m/s], and Coulomb logarithm `coulomb_log`.
Scalar quantities (`n`, `T`, `coulomb_log`) and `u` may be constants or spatial/time
callables (or `Field` / `GPUGrid` / `GPUGridSlab` objects) returning values in `(r, t)`.
"""
struct BackgroundPlasma{Q <: Real, M <: Real, N, T, U, L, K <: Real, E <: Real}
    q::Q
    m::M
    n::N
    T::T
    u::U
    coulomb_log::L
    kB::K
    eps0::E
end

function BackgroundPlasma(
        species, n, T;
        u = ZeroField(),
        coulomb_log = 15.0,
        kB::Real = KB_SI,
        eps0::Real = EPS0_SI
    )
    return BackgroundPlasma(;
        q = species.q, m = species.m, n, T, u, coulomb_log, kB, eps0
    )
end

function BackgroundPlasma(;
        species = Proton,
        q = nothing,
        m = nothing,
        n,
        T,
        u = ZeroField(),
        coulomb_log = 15.0,
        kB::Real = KB_SI,
        eps0::Real = EPS0_SI
    )
    q_val = float(@something q species.q)
    m_val = float(@something m species.m)
    m_val > 0 || throw(ArgumentError("Background plasma mass `m` must be positive; got $m_val."))
    n_f = _prepare_scalar_field(n)
    T_f = _prepare_scalar_field(T)
    u_f = _prepare_vec_field(u)
    ln_f = _prepare_scalar_field(coulomb_log)
    n_f isa Real && n_f < 0 &&
        throw(ArgumentError("Background density `n` must be non-negative; got $n_f."))
    T_f isa Real && T_f < 0 &&
        throw(ArgumentError("Background temperature `T` must be non-negative; got $T_f."))
    ln_f isa Real && ln_f <= 0 &&
        throw(ArgumentError("Coulomb logarithm must be positive; got $ln_f."))
    kB > 0 || throw(ArgumentError("Boltzmann constant `kB` must be positive; got $kB."))
    eps0 > 0 || throw(ArgumentError("Vacuum permittivity `eps0` must be positive; got $eps0."))
    P = promote_type(typeof(q_val), typeof(m_val), typeof(kB), typeof(eps0))
    return BackgroundPlasma{
        P, P, typeof(n_f), typeof(T_f), typeof(u_f), typeof(ln_f), P, P,
    }(P(q_val), P(m_val), n_f, T_f, u_f, ln_f, P(kB), P(eps0))
end

function Adapt.adapt_structure(to, bg::BackgroundPlasma)
    return BackgroundPlasma(
        bg.q,
        bg.m,
        Adapt.adapt(to, bg.n),
        Adapt.adapt(to, bg.T),
        Adapt.adapt(to, bg.u),
        Adapt.adapt(to, bg.coulomb_log),
        bg.kB,
        bg.eps0
    )
end

"""
    AbstractNeutralBackground

Abstract supertype for `isbits`-friendly background neutral gas descriptors used by
[`MCCCollision`](@ref).
"""
abstract type AbstractNeutralBackground end

"""
    BackgroundNeutral(m, n, T; u = ZeroField(), kB = KB_SI)
    BackgroundNeutral(; m, n, T, u = ZeroField(), kB = KB_SI)

Prescribed background neutral gas with particle mass `m` [kg], number density `n` [m⁻³],
temperature `T` [K], and bulk velocity `u` [m/s]. `n`, `T`, and `u` may be constants or
spatial/time callables.
"""
struct BackgroundNeutral{M <: Real, N, T, U, K <: Real} <: AbstractNeutralBackground
    m::M
    n::N
    T::T
    u::U
    kB::K
end

function BackgroundNeutral(m::Real, n, T; u = ZeroField(), kB::Real = KB_SI)
    m_val = float(m)
    m_val > 0 || throw(ArgumentError("Neutral mass `m` must be positive; got $m."))
    n_f = _prepare_scalar_field(n)
    T_f = _prepare_scalar_field(T)
    u_f = _prepare_vec_field(u)
    n_f isa Real && n_f < 0 &&
        throw(ArgumentError("Neutral density `n` must be non-negative; got $n_f."))
    T_f isa Real && T_f < 0 &&
        throw(ArgumentError("Neutral temperature `T` must be non-negative; got $T_f."))
    kB > 0 || throw(ArgumentError("Boltzmann constant `kB` must be positive; got $kB."))
    P = promote_type(typeof(m_val), typeof(kB))
    return BackgroundNeutral{P, typeof(n_f), typeof(T_f), typeof(u_f), P}(
        P(m_val), n_f, T_f, u_f, P(kB)
    )
end

function BackgroundNeutral(; m::Real, n, T, u = ZeroField(), kB::Real = KB_SI)
    return BackgroundNeutral(m, n, T; u, kB)
end

function Adapt.adapt_structure(to, bg::BackgroundNeutral)
    return BackgroundNeutral(
        bg.m,
        Adapt.adapt(to, bg.n),
        Adapt.adapt(to, bg.T),
        Adapt.adapt(to, bg.u),
        bg.kB
    )
end

@inline _neutral_mass(bg::BackgroundNeutral, ::Type{T}) where {T} = T(bg.m)

@inline function _neutral_local_state(
        bg::BackgroundNeutral, r::SVector{3, T}, t
    ) where {T}
    n_n = T(_eval_scalar(bg.n, r, t))
    if n_n <= zero(T)
        return (n = zero(T), u = zero(SVector{3, T}), T = zero(T))
    end
    T_n = max(zero(T), T(_eval_scalar(bg.T, r, t)))
    u_n = SVector{3, T}(_eval_vec(bg.u, r, t))
    return (n = n_n, u = u_n, T = T_n)
end

@inline _local_neutral_n(loc) = loc.n
@inline _local_neutral_u(loc) = loc.u

@inline function _local_neutral_vth_rms(
        ::Type{T}, bg::BackgroundNeutral, loc, m_n::T
    ) where {T}
    return loc.T > zero(T) ? sqrt(T(3) * (T(bg.kB) / m_n) * loc.T) : zero(T)
end

@inline _neutral_component_index(::AbstractNeutralBackground) = Int16(0)

"""
    ExosphereBackground(model::Exosphere.AbstractNeutralModel; species = 1, kB = KB_SI)
    ExosphereBackground(model::Exosphere.AbstractNeutralModel, scale::Exosphere.UnitScale; species = 1)
    ExosphereBackground(pop::Exosphere.NeutralPopulation; kB = KB_SI)
    ExosphereBackground(pop::Exosphere.NeutralPopulation, scale::Exosphere.UnitScale)

Adapter wrapping an `Exosphere.jl` neutral model or `NeutralPopulation` as an
[`AbstractNeutralBackground`](@ref) for [`MCCCollision`](@ref) and
[`NeutralAtmosphere`](@ref). Requires `Exosphere.jl` to be loaded.
"""
struct ExosphereBackground{M, S, K <: Real} <: AbstractNeutralBackground
    model::M
    kB::K
    function ExosphereBackground{M, S, K}(model::M, kB::K) where {M, S, K <: Real}
        S isa Int && S >= 1 || throw(
            ArgumentError(
                "ExosphereBackground species index must be a positive Int; got $S."
            )
        )
        isfinite(kB) && kB > zero(kB) || throw(
            ArgumentError("Boltzmann constant `kB` must be positive and finite; got $kB.")
        )
        return new{M, S, K}(model, kB)
    end
end

function ExosphereBackground(args...; kwargs...)
    throw(
        ArgumentError(
            "ExosphereBackground requires Exosphere.jl. Run `using Exosphere` first."
        )
    )
end

function Adapt.adapt_structure(to, bg::ExosphereBackground{M, S}) where {M, S}
    m_dev = Adapt.adapt(to, bg.model)
    return ExosphereBackground{typeof(m_dev), S, typeof(bg.kB)}(m_dev, bg.kB)
end

@inline _neutral_component_index(::ExosphereBackground{M, S}) where {M, S} = Int16(S)

"""
    sample_photoions([rng], model::Exosphere.AbstractNeutralModel, grid::Exosphere.CartesianNeutralGrid,
                     ν_photo, nparticles; species = 1, dt = nothing, rcut = nothing, t = nothing,
                     kB = KB_SI, FT = Float64) -> (; xv, weights, total_rate)
    sample_photoions([rng], model, lo, hi, dims, ν_photo, nparticles; ...)
    sample_photoions([rng], field::Exosphere.GriddedNeutralField, ν_photo, nparticles; ...)
    sample_photoions([rng], model, grid_or_bounds, scale::Exosphere.UnitScale, ν_photo, nparticles; ...)

Sample `nparticles` weighted initial pickup-ion / photoion 6D states `xv::Matrix{FT}` (`(nparticles, 6)`)
using adaptive box quadrature and `Exosphere.local_vdf`.
Returns `(; xv, weights, total_rate)` where `weights` is `total_rate / nparticles` (or
`total_rate * dt / nparticles` when `dt` is supplied). Requires `Exosphere.jl` to be loaded.
"""
function sample_photoions(args...; kwargs...)
    throw(
        ArgumentError(
            "sample_photoions requires Exosphere.jl. Run `using Exosphere` first."
        )
    )
end
