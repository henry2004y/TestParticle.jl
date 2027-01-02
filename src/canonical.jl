# Canonical equations.

# ∇(A ⋅ v) at fixed v; dropped by dispatch for an absent `A`, as `_eval_field` does.
@inline _grad_A_v(grad_A, x, t, v) = grad_A(x, t) * v
_grad_A_v(::ZeroField, x, t, v) = ZeroVector()

@inline _kinetic_momentum(x, p_can, p, t) =
    p_can - p.q * _eval_field(eltype(x), p.pf.A, x, t)

@inline _kinetic_to_velocity(p_kin, ::Canonical, p) = p_kin / p.m
@inline _kinetic_to_velocity(p_kin, ::RelativisticCanonical, p) =
    p_kin / (p.m * √(1 + (p_kin ⋅ p_kin) / (p.m * p.c)^2))

_velocity_to_kinetic(v, ::Canonical, p) = p.m * v
_velocity_to_kinetic(v, ::RelativisticCanonical, p) = p.m * v / √(1 - (v ⋅ v) / p.c^2)

_kinetic_energy(p², ::Canonical, p) = p² / (2 * p.m)
_kinetic_energy(p², ::RelativisticCanonical, p) = √(p.m^2 * p.c^4 + p.c^2 * p²)

@inline function _trace_canonical(y, model, p, t)
    (; q, pf) = p
    x = get_x(y)
    p_can = get_v(y)
    v = _kinetic_to_velocity(_kinetic_momentum(x, p_can, p, t), model, p)

    grad_phi = _eval_field(eltype(x), pf.grad_phi, x, t)
    dp_raw = q * _grad_A_v(pf.grad_A, x, t, v) - q * grad_phi
    dp = dp_raw isa ZeroVector ?
        zero(SVector{3, promote_type(eltype(v), typeof(q))}) : SVector{3}(dp_raw)
    return vcat(v, dp)
end

"""
    trace_canonical(y, p, t)

Out-of-place right-hand side for the non-relativistic [`Canonical`](@ref) equations with
state `y = [x..., p...]` and parameters `p` from [`prepare_canonical`](@ref).
"""
trace_canonical(y, p, t) = _trace_canonical(y, Canonical(), p, t)

"""
    trace_canonical!(dy, y, p, t)

In-place right-hand side for the non-relativistic [`Canonical`](@ref) equations with state
`y = [x..., p...]` and parameters `p` from [`prepare_canonical`](@ref).
"""
trace_canonical!(dy, y, p, t) = _store!(dy, @inline trace_canonical(y, p, t))

"""
    trace_canonical_relativistic(y, p, t)

Out-of-place right-hand side for the [`RelativisticCanonical`](@ref) equations with state
`y = [x..., p...]` and parameters `p` from [`prepare_canonical`](@ref).
"""
trace_canonical_relativistic(y, p, t) = _trace_canonical(y, RelativisticCanonical(), p, t)

"""
    trace_canonical_relativistic!(dy, y, p, t)

In-place right-hand side for the [`RelativisticCanonical`](@ref) equations with state
`y = [x..., p...]` and parameters `p` from [`prepare_canonical`](@ref).
"""
trace_canonical_relativistic!(dy, y, p, t) =
    _store!(dy, @inline trace_canonical_relativistic(y, p, t))

"""
    velocity_to_canonical(xv, p; model = Canonical(), t = 0.0)

Canonical state `[x..., p...]` of the state `xv = [x..., v...]`, with `p` from
[`prepare_canonical`](@ref). [`canonical_to_velocity`](@ref) is the inverse.
"""
function velocity_to_canonical(xv::AbstractVector, p; model = Canonical(), t = 0.0)
    x = get_x(xv)
    p_kin = _velocity_to_kinetic(get_v(xv), model, p)
    return vcat(x, p_kin + p.q * _eval_field(eltype(x), p.pf.A, x, t))
end

"""
    canonical_to_velocity(u, p; model = Canonical(), t = 0.0)

State `[x..., v...]` of the canonical state `u = [x..., p...]`.
"""
function canonical_to_velocity(u::AbstractVector, p; model = Canonical(), t = 0.0)
    x = get_x(u)
    return vcat(x, _kinetic_to_velocity(_kinetic_momentum(x, get_v(u), p, t), model, p))
end

"""
    canonical_hamiltonian(u, p, t = 0.0; model = Canonical())

Evaluate the canonical Hamiltonian `H(x, p, t)` for canonical state `u = [x..., p...]` and
parameters `p` from [`prepare_canonical`](@ref).
"""
function canonical_hamiltonian(u::AbstractVector, p, t = 0.0; model = Canonical())
    x = get_x(u)
    p_kin = _kinetic_momentum(x, get_v(u), p, t)
    phi = p.pf.phi isa ZeroField ? zero(eltype(x)) : p.pf.phi(x, t)
    return _kinetic_energy(p_kin ⋅ p_kin, model, p) + p.q * phi
end
