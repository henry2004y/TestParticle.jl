@inline function _get_B_jacobian(x::SVector{3, T}, t, Bfunc) where {T}
    Tag = ForwardDiff.Tag{typeof(Bfunc), T}
    D = ForwardDiff.Dual{Tag, T, 3}
    z = zero(T)
    o = one(T)
    x_dual = SVector{3, D}(
        D(x[1], ForwardDiff.Partials((o, z, z))),
        D(x[2], ForwardDiff.Partials((z, o, z))),
        D(x[3], ForwardDiff.Partials((z, z, o))),
    )
    b = Bfunc(x_dual, t)
    b1, b2, b3 = b[1], b[2], b[3]
    B = SVector{3}(
        ForwardDiff.value(Tag, b1),
        ForwardDiff.value(Tag, b2),
        ForwardDiff.value(Tag, b3),
    )
    JB = SMatrix{3, 3}(
        ForwardDiff.partials(Tag, b1, 1),
        ForwardDiff.partials(Tag, b2, 1),
        ForwardDiff.partials(Tag, b3, 1),
        ForwardDiff.partials(Tag, b1, 2),
        ForwardDiff.partials(Tag, b2, 2),
        ForwardDiff.partials(Tag, b3, 2),
        ForwardDiff.partials(Tag, b1, 3),
        ForwardDiff.partials(Tag, b2, 3),
        ForwardDiff.partials(Tag, b3, 3),
    )
    return B, JB
end

@inline function _get_B_jacobian(x, t, Bfunc)
    result = DiffResults.JacobianResult(x)
    result = ForwardDiff.jacobian!(result, r -> Bfunc(r, t), x)
    JB = DiffResults.jacobian(result)
    B = DiffResults.value(result)
    return B, JB
end

@inline function _get_B_jacobian(x, t, ::ZeroField)
    return zero(x), zeros(eltype(x), 3, 3)
end

@inline function _get_B_jacobian(x::SVector{3, T}, t, ::ZeroField) where {T}
    return zero(x), zero(SMatrix{3, 3, T, 9})
end

"""
    get_magnetic_properties(x, t, Bfunc)

Calculate magnetic field properties at position `x` and time `t`.
Returns the NamedTuple `(; B, ∇B, κ, b̂, Bmag, JB)`:
- `B`: Magnetic field vector
- `∇B`: Gradient of magnetic field magnitude
- `κ`: Curvature vector `(b̂ ⋅ ∇) b̂`
- `b̂`: Unit magnetic field vector
- `Bmag`: Magnitude of B
- `JB`: Jacobian of B, `JB[i, j] = ∂Bᵢ/∂xⱼ`

`∇B`, `κ` and `b̂` are zero in a magnetic null.
"""
@muladd @inline function get_magnetic_properties(x, t, Bfunc)
    B, JB = _get_B_jacobian(x, t, Bfunc)

    B2 = sum(abs2, B)
    if iszero(B2)
        vzero = zero(B)
        return (; B, ∇B = vzero, κ = vzero, b̂ = vzero, Bmag = zero(float(eltype(B))), JB)
    end
    Bmag = sqrt(B2)
    inv_Bmag = inv(Bmag)
    b̂ = B * inv_Bmag
    ∇B = JB' * b̂
    κ = (JB * b̂ - b̂ * (∇B ⋅ b̂)) * inv_Bmag

    return (; B, ∇B, κ, b̂, Bmag, JB)
end

"""
    get_curvature_radius(x, t, Bfunc)

Calculate the radius of curvature of the magnetic field at position `x` and time `t`.
Returns `Inf` if the field is zero or the field lines are straight.
"""
@inline function get_curvature_radius(x, t, Bfunc)
    (; κ) = get_magnetic_properties(x, t, Bfunc)

    k2 = sum(abs2, κ)
    return iszero(k2) ? oftype(float(k2), Inf) : inv(sqrt(k2))
end

"""
    get_adiabaticity(r, Bfunc, q, m, μ, t=0.0; vpar=0)
    get_adiabaticity(r, Bfunc, μ, t=0.0; species = Proton, vpar=0)

Calculate the adiabaticity parameter `ϵ = ρ / Rc` at position `r` and time `t`.
`ρ = √(vpar² + 2μ|B|/m) / (|q/m| |B|)` is the total-speed gyroradius and `Rc` is
the radius of curvature of the magnetic field.
"""
@inline function _total_speed(vpar, μ, m, Bmag)
    v2 = vpar * vpar + 2 * (μ / m) * Bmag
    return iszero(v2) ? zero(float(v2)) : sqrt(v2)
end

@inline function get_adiabaticity(r, Bfunc, q, m, μ, t = 0.0; vpar = 0)
    (; κ, Bmag) = get_magnetic_properties(r, t, Bfunc)
    iszero(Bmag) && return oftype(float(Bmag), Inf)

    q2m = q / m
    ρ = _total_speed(vpar, μ, m, Bmag) / (abs(q2m) * Bmag) # Gyroradius
    k2 = sum(abs2, κ)

    return iszero(k2) ? zero(float(k2)) : ρ * sqrt(k2)
end

function get_adiabaticity(r, Bfunc, μ, t::Number = 0.0; species = Proton, vpar = 0)
    return get_adiabaticity(r, Bfunc, species.q, species.m, μ, t; vpar)
end

# At the particle, not its guiding center: near a field null `x - ρ` lands far away in the
# strong field, and `ϵ` there would read as adiabatic.
function get_adiabaticity(xv, p::NamedTuple, t; model = _state_model(xv))
    x = get_x(xv)
    mp = get_magnetic_properties(x, t, p.B)
    iszero(mp.Bmag) && return oftype(float(mp.Bmag), Inf)
    q, m, vpar, μ = _adiabatic_particle(
        model, xv, p, _eval_E_with_B(p.E, p.B, mp.B, x, t), mp.b̂, mp.Bmag
    )
    return _adiabaticity_components(mp, q, m, μ, vpar)[1]
end

"""
    get_adiabaticity(sol::AbstractODESolution)

Calculate the adiabaticity parameter `ϵ` from a solution `sol` at all time steps.
The model, parameters `q`, `m` and `Bfunc` are extracted from `sol.prob`.
"""
function get_adiabaticity(sol::AbstractODESolution)
    p = sol.prob.p
    model = _model(sol.prob)
    return Float64[get_adiabaticity(u, p, t; model) for (u, t) in zip(sol.u, sol.t)]
end

"""
    get_adiabaticity(sol::AbstractODESolution, t)

Calculate the adiabaticity parameter `ϵ` from a solution `sol` at time `t`.
`t` must be a scalar.
"""
function get_adiabaticity(sol::AbstractODESolution, t)
    return get_adiabaticity(sol(t), sol.prob.p, t; model = _model(sol.prob))
end

"""
    adiabaticity_components(x, Bfunc, q, m, μ, t = 0.0; vpar = 0)
    adiabaticity_components(x, Bfunc, μ, t = 0.0; species = Proton, vpar = 0)

Return the tuple `(ε_curv, ε_gradB, ε_jac)` of first-order adiabaticity
parameters at position `x` and time `t`:
- `ε_curv  = ρ / R_c` (curvature drift; the definition used by
  [`get_adiabaticity`](@ref)),
- `ε_gradB = ρ / L_B` (grad-B drift; CHIMP's `eGC`), with
  `L_B = |B| / |∇B|` the magnetic-field length scale,
- `ε_jac   = ρ · ‖JB‖_F / |B|` (CHIMP's all-in-one criterion; `JB` is the
  Jacobian of `B` and `‖JB‖_F` its Frobenius norm). Because
  `‖JB‖_F² = |∇B|² + |B|²|κ|² + |B|²τ² + shear`, this folds curvature,
  grad-B, torsion and shear into one number, so it switches to full orbit in
  non-adiabatic regions that `ε_curv`/`ε_gradB` miss (e.g. a field whose
  direction rotates in space with constant magnitude). It always satisfies
  `ε_jac ≥ max(ε_curv, ε_gradB)`.

`ρ = √(vpar² + 2 μ |B| / m) / (|q/m| |B|)` is the total-speed gyroradius. When
`|B| = 0` all three components are `Inf`.
"""
@inline function adiabaticity_components(x, Bfunc, q, m, μ, t = 0.0; vpar = 0)
    return _adiabaticity_components(get_magnetic_properties(x, t, Bfunc), q, m, μ, vpar)
end

"""
    _adiabaticity_components(mp, q, m, μ, vpar = 0)

Same as [`adiabaticity_components`](@ref) but taking the
[`get_magnetic_properties`](@ref) output `mp` instead of recomputing it, for
callers that already have the field derivatives in hand.
"""
@inline function _adiabaticity_components(mp, q, m, μ, vpar = 0)
    (; ∇B, κ, Bmag, JB) = mp
    if iszero(Bmag)
        inf_T = oftype(float(Bmag), Inf)
        return (inf_T, inf_T, inf_T)
    end

    q2m = q / m
    ρ = _total_speed(vpar, μ, m, Bmag) / (abs(q2m) * Bmag)
    k2 = sum(abs2, κ)
    g2 = sum(abs2, ∇B)
    j2 = sum(abs2, JB)
    ε_curv = iszero(k2) ? zero(float(k2)) : ρ * sqrt(k2)
    ε_gradB = iszero(g2) ? zero(float(g2)) : ρ * sqrt(g2) / Bmag

    # CHIMP's full criterion: ε = ρ · ‖JB‖_F / |B|, where ‖JB‖_F is the
    # Frobenius norm of the B-Jacobian. This dominates both ε_curv and ε_gradB.
    ε_jac = iszero(j2) ? zero(float(j2)) : ρ * sqrt(j2) / Bmag

    return (ε_curv, ε_gradB, ε_jac)
end

function adiabaticity_components(x, Bfunc, μ, t::Number = 0.0; species = Proton, vpar = 0)
    return adiabaticity_components(x, Bfunc, species.q, species.m, μ, t; vpar)
end
