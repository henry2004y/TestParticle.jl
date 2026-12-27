struct Vec3
    x::Float64
    y::Float64
    z::Float64
end

struct Vec3f
    x::Float32
    y::Float32
    z::Float32
end

struct State6
    r::Vec3
    u::Vec3
end

struct GCState5
    x::Float64
    y::Float64
    z::Float64
    upar::Float64
    mu::Float64
end

const C_SI = 2.99792458e8
const EV_SI = 1.602176634e-19
const R_EARTH = 6.371e6
const BMOMENT_EARTH = Vec3(0.0, 0.0, -7.94e22)
const Q_PROTON = 1.602176634e-19
const M_PROTON = 1.67262192369e-27
const Q_ELECTRON = -1.602176634e-19
const M_ELECTRON = 9.1093837015e-31
const Q_POSITRON = 1.602176634e-19
const M_POSITRON = 9.1093837015e-31
const MU0_OVER_4PI = 1.0e-7

@inline Base.:+(a::Vec3, b::Vec3)::Vec3 = Vec3(a.x + b.x, a.y + b.y, a.z + b.z)
@inline Base.:-(a::Vec3, b::Vec3)::Vec3 = Vec3(a.x - b.x, a.y - b.y, a.z - b.z)
@inline Base.:-(a::Vec3)::Vec3 = Vec3(-a.x, -a.y, -a.z)
@inline Base.:*(s::Float64, a::Vec3)::Vec3 = Vec3(s * a.x, s * a.y, s * a.z)
@inline Base.:*(a::Vec3, s::Float64)::Vec3 = Vec3(a.x * s, a.y * s, a.z * s)
@inline Base.:/(a::Vec3, s::Float64)::Vec3 = Vec3(a.x / s, a.y / s, a.z / s)

@inline _to_tup3(v::Vec3)::NTuple{3, Float64} = (v.x, v.y, v.z)
@inline _from_tup3(t::NTuple{3, Float64})::Vec3 = Vec3(t[1], t[2], t[3])

@inline function Base.:+(a::GCState5, b::GCState5)::GCState5
    return GCState5(
        a.x + b.x, a.y + b.y, a.z + b.z, a.upar + b.upar, a.mu + b.mu,
    )
end

@inline function Base.:*(s::Float64, a::GCState5)::GCState5
    return GCState5(s * a.x, s * a.y, s * a.z, s * a.upar, s * a.mu)
end

@inline dot3(a::Vec3, b::Vec3)::Float64 = muladd(a.x, b.x, muladd(a.y, b.y, a.z * b.z))

@inline function cross3(a::Vec3, b::Vec3)::Vec3
    return Vec3(
        muladd(a.y, b.z, -a.z * b.y),
        muladd(a.z, b.x, -a.x * b.z),
        muladd(a.x, b.y, -a.y * b.x),
    )
end

@inline norm2(a::Vec3)::Float64 = dot3(a, a)
@inline norm3(a::Vec3)::Float64 = sqrt(norm2(a))
@inline isfinite3(a::Vec3)::Bool = isfinite(a.x) && isfinite(a.y) && isfinite(a.z)
@inline iszero3(a::Vec3)::Bool = a.x == 0.0 && a.y == 0.0 && a.z == 0.0

@inline function isfinite_gc(y::GCState5)::Bool
    return isfinite(y.x) && isfinite(y.y) && isfinite(y.z) &&
        isfinite(y.upar) && isfinite(y.mu)
end

@inline function sph2cart3(r::Float64, theta::Float64, phi::Float64)::Vec3
    st, ct = sincos(theta)
    sp, cp = sincos(phi)
    return Vec3(r * st * cp, r * st * sp, r * ct)
end

function unit_perp_vectors(bhat::Vec3)::Tuple{Vec3, Vec3}
    ax = abs(bhat.x)
    ay = abs(bhat.y)
    az = abs(bhat.z)
    ref = if ax <= ay && ax <= az
        Vec3(1.0, 0.0, 0.0)
    elseif ay <= az
        Vec3(0.0, 1.0, 0.0)
    else
        Vec3(0.0, 0.0, 1.0)
    end
    p1 = cross3(ref, bhat)
    n1 = norm3(p1)
    e1 = n1 > 0.0 ? p1 / n1 : Vec3(1.0, 0.0, 0.0)
    e2 = cross3(bhat, e1)
    return e1, e2
end
