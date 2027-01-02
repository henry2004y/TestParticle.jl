# Construction of tracing parameters.

"""
    is_time_dependent(f::Function)

Judge whether the field function is time dependent.
"""
is_time_dependent(f) = applicable(f, zeros(3), 0.0) || applicable(f, zeros(6), 0.0)

is_time_dependent(::AbstractField{itd}) where {itd} = itd
is_time_dependent(::AbstractFieldInterpolator) = false
is_time_dependent(::Union{LazyTimeInterpolator, _LazyFieldComponent}) = true

"""
    Field(f; time_dependent=is_time_dependent(f))
    Field{itd}(f)

Wrap `f(x)` or `f(x, t)` as a field. Automatic detection prefers the two-argument
signature; set `time_dependent` or `itd` explicitly for ambiguous,
input-type-specific, or statically compiled callables.
"""
struct Field{itd, F} <: AbstractField{itd}
    field_function::F
    function Field{itd, F}(field_function::F) where {itd, F}
        return isa(itd, Bool) ? new(field_function) : throw(ArgumentError("itd must be a boolean."))
    end
end

@inline Field{itd}(f::F) where {itd, F} = Field{itd, F}(f)

Base.@constprop :aggressive function Field(
        f; time_dependent::Bool = is_time_dependent(f)
    )
    return time_dependent ? Field{true, typeof(f)}(f) : Field{false, typeof(f)}(f)
end

@inline (f::Field{true})(xu, t) = getfield(f, :field_function)(xu, t)
@inline function (f::Field{true})(xu)
    throw(ArgumentError("Time-dependent field function must have a time argument."))
end
@inline (f::Field{false})(xu, t) = getfield(f, :field_function)(xu)
@inline (f::Field{false})(xu) = getfield(f, :field_function)(xu)

@inline function _get_B_jacobian(
        x::SVector{3}, t,
        f::Field{false, <:GPUGrid{3, CartesianCoords{(1, 2, 3)}, X, <:SVector{3}}}
    ) where {X}
    return value_and_jacobian(f.field_function, x)
end

@inline function _get_B_jacobian(
        x::SVector{3}, t,
        f::Field{
            true,
            <:GPUGridSlab{
                <:GPUGrid{3, CartesianCoords{(1, 2, 3)}, X1, <:SVector{3}},
                <:GPUGrid{3, CartesianCoords{(1, 2, 3)}, X2, <:SVector{3}},
            },
        }
    ) where {X1, X2}
    return value_and_jacobian(f.field_function, x, t)
end

"""
    jacobian(f, x[, t])

Compute the spatial Jacobian `J[i, j] = ∂fᵢ/∂xⱼ` of field `f` at position `x` (and time `t`
for time-dependent fields). Uses analytical derivatives for field interpolators and
`ForwardDiff.jacobian` otherwise.
"""
function jacobian(f::Field{true}, xu, t)
    return jacobian(f.field_function, xu, t)
end

function jacobian(f::Field{false}, xu, t)
    return jacobian(f.field_function, xu)
end

function jacobian(f, xu, t)
    return ForwardDiff.jacobian(r -> f(r, t), xu)
end

"""
    derivative_t(f, x, t)

Compute the partial time derivative `∂f/∂t` of field `f` at position `x` and time `t`.
Returns `zero(x)` for time-independent fields, and uses analytical interpolation or
`ForwardDiff.derivative` otherwise.
"""
function derivative_t(f::Field{true}, xu, t)
    return derivative_t(f.field_function, xu, t)
end

function derivative_t(f::AbstractField{false}, xu, t)
    return zero(xu)
end

function derivative_t(f, xu, t)
    return ForwardDiff.derivative(τ -> f(xu, τ), t)
end

function Base.show(io::IO, f::Field)
    println(io, "Field with interpolation support")
    return println(io, "Time-dependent: ", is_time_dependent(f))
end

function Base.getproperty(f::Field, sym::Symbol)
    if sym === :field_function
        fn = getfield(f, :field_function)
        return fn isa ErasedFunction ? fn.raw : fn
    end
    return getfield(f, sym)
end

function Adapt.adapt_structure(to, f::Field{itd}) where {itd}
    adapted = Adapt.adapt(to, getfield(f, :field_function))
    return Field{itd, typeof(adapted)}(adapted)
end

include("erased.jl")

Base.@constprop :aggressive prepare_field(f; erased::Bool = false) =
    erased ? ErasedField(f) : Field(f)
Base.@constprop :aggressive prepare_field(
    f::AbstractField; erased::Bool = false
) = erased ? ErasedField(f) : f
@inline prepare_field(f::ZeroField; erased::Bool = false) = f
@inline prepare_field(::Nothing; erased::Bool = false) = ZeroField()

@muladd @inline function _project_perp(E, B)
    B² = B ⋅ B
    if iszero(B²)
        return float(E + zero(B))
    end
    return E - ((E ⋅ B) / B²) * B
end
@inline _project_perp(E::ZeroVector, B) = E
@inline _project_perp(E, ::ZeroVector) = E
@inline _project_perp(E::ZeroVector, ::ZeroVector) = E

"""
    PerpField(E, B)

Wrap electric and magnetic fields `E` and `B` so evaluating `PerpField(E, B)` at `(x[, t])`
returns the perpendicular component ``\\mathbf{E}_\\perp = \\mathbf{E} -
((\\mathbf{E} \\cdot \\mathbf{B}) / |\\mathbf{B}|^2)\\mathbf{B}``. At a magnetic null
(`B ⋅ B == 0`), `E` is returned unchanged to avoid `0/0` `NaN`s.

Use `PerpField(E, B)` when only precomputed ideal-MHD `E` and `B` grids are available and
independent interpolation introduces a spurious parallel electric field ``E_\\parallel``.
When passed alongside the same `B` to [`prepare`](@ref), solvers evaluate `B` only once per
step.

# Examples
```jldoctest
julia> B(x) = SA[0.0, 0.0, 1.0];

julia> E(x) = SA[1.0, 0.0, 0.5];

julia> E_perp = TestParticle.PerpField(E, B);

julia> E_perp(SA[0.0, 0.0, 0.0])
3-element SVector{3, Float64} with indices SOneTo(3):
 1.0
 0.0
 0.0
```
"""
struct PerpField{itd, FE <: AbstractField, FB <: AbstractField} <: AbstractField{itd}
    E::FE
    B::FB
    function PerpField{itd, FE, FB}(E::FE, B::FB) where {itd, FE, FB}
        return isa(itd, Bool) ? new(E, B) : throw(ArgumentError("itd must be a boolean."))
    end
end

function PerpField(E, B)
    (E isa AbstractArray || B isa AbstractArray) && throw(
        ArgumentError("Array fields require build_interpolator(A, grids; bc).")
    )
    fE = prepare_field(E)
    fB = prepare_field(B)
    return (is_time_dependent(fE) || is_time_dependent(fB)) ?
        PerpField{true, typeof(fE), typeof(fB)}(fE, fB) :
        PerpField{false, typeof(fE), typeof(fB)}(fE, fB)
end

@inline (f::PerpField{true})(xu, t) = _project_perp(f.E(xu, t), f.B(xu, t))
@inline function (f::PerpField{true})(xu)
    throw(ArgumentError("Time-dependent field function must have a time argument."))
end
@inline (f::PerpField{false})(xu, t) = _project_perp(f.E(xu), f.B(xu))
@inline (f::PerpField{false})(xu) = _project_perp(f.E(xu), f.B(xu))

function Adapt.adapt_structure(to, f::PerpField{itd}) where {itd}
    E_adapted = Adapt.adapt(to, f.E)
    B_adapted = Adapt.adapt(to, f.B)
    return PerpField{itd, typeof(E_adapted), typeof(B_adapted)}(E_adapted, B_adapted)
end

function Base.show(io::IO, f::PerpField)
    println(io, "PerpField projecting E perpendicular to B")
    return println(io, "Time-dependent: ", is_time_dependent(f))
end

@inline _eval_E_with_B(Efunc, Bfunc, B, x, t) = Efunc(x, t)
@inline function _eval_E_with_B(ef::PerpField, Bfunc, B, x, t)
    B_proj = ef.B === Bfunc ? B : ef.B(x, t)
    return _project_perp(ef.E(x, t), B_proj)
end

@inline _eval_EB(::Type{T}, Efunc, Bfunc, x, t) where {T} =
    (_eval_field(T, Efunc, x, t), _eval_field(T, Bfunc, x, t))
@inline function _eval_EB(::Type{T}, ef::PerpField, Bfunc, x, t) where {T}
    B = _eval_field(T, Bfunc, x, t)
    E_raw = _eval_field(T, ef.E, x, t)
    B_proj = ef.B === Bfunc ? B : _eval_field(T, ef.B, x, t)
    return _project_perp(E_raw, B_proj), B
end

@inline _eval_EB(Efunc, Bfunc, x, t) = (Efunc(x, t), Bfunc(x, t))
@inline function _eval_EB(ef::PerpField, Bfunc, x, t)
    B = Bfunc(x, t)
    E_raw = ef.E(x, t)
    B_proj = ef.B === Bfunc ? B : ef.B(x, t)
    return _project_perp(E_raw, B_proj), B
end


"""
    prepare(; E=nothing, B=nothing, F=nothing, species=Proton, q, m, c, erased=false)

Build particle parameters `(; q, q2m, m, E, B, F)` from callable electric, magnetic, and
external force fields, for every model. Omitted fields are zero. Each callable accepts `x` or
`(x, t)` and returns three components. Construct numerical fields with
[`build_interpolator`](@ref) before calling `prepare`. See [`Field`](@ref) to select the
calling convention. `q` and `m` override `species`; `c` sets the relativistic speed of light.
Particle constants take the float type of the state when traced. `erased = true` wraps each
field in an [`ErasedField`](@ref), whose type does not depend on the field function, for
uniform dispatch and static compilation. All equations, pushers, and built-in species follow
SI electromagnetic conventions (``\\mathbf{E} + \\mathbf{v} \\times \\mathbf{B}``, no
``1/c`` factor). For Gaussian CGS inputs, convert fields and states to SI or normalize to
dimensionless units (`q = ±1`, `m = 1`, plus `c = c_phys / V₀` or `c = 1` when relativistic)
before calling `prepare`.

# Examples
```jldoctest
julia> B(x) = SA[0.0, 0.0, 1.0e-8];

julia> p = prepare(; B, species = Proton);

julia> P = TestParticle.get_gyroperiod(1.0e-8);

julia> u0 = SA[1.0, 0.0, 0.0, 0.0, 1.0, 0.0];

julia> prob = TraceProblem(u0, (0.0, P), p);

julia> sol1 = solve(prob, Vern7(); reltol = 1.0e-9, abstol = 1.0e-9);

julia> sol2 = solve(prob, Boris(); dt = P / 1000);

julia> isapprox(sol1.u[end], u0; atol = 1.0e-6)
true

julia> isapprox(sol2.u[end], u0; atol = 1.0e-4)
true
```
"""
Base.@constprop :aggressive function prepare(;
        E = nothing, B = nothing, F = nothing, species = Proton,
        q = nothing, m = nothing, c = nothing, erased::Bool = false
    )
    (E isa AbstractArray || B isa AbstractArray || F isa AbstractArray) && throw(
        ArgumentError(
            "Array fields require build_interpolator(A, grids; bc)."
        )
    )
    q = @something q species.q
    m = @something m species.m
    E_f = prepare_field(E; erased)
    B_f = prepare_field(B; erased)
    F_f = prepare_field(F; erased)
    p = (; q, q2m = q / m, m, E = E_f, B = B_f, F = F_f)
    isnothing(c) && return p
    return (; p..., c)
end

"""
    prepare_canonical(;
        phi = nothing, A = nothing, grad_phi = nothing, grad_A = nothing,
        species = Proton, q = nothing, m = nothing, c = c
    )

Return parameters `(; q, m, c, pf)` for `TraceCanonicalProblem`, with the
[`PotentialField`](@ref) `pf` of scalar potential `phi(x[, t])` and vector potential
`A(x[, t])`; `nothing` is an absent potential. Gradients that are not given are computed
with `ForwardDiff`. `grad_A(x[, t])[i, j]` is ``∂A_j/∂x_i``, so that `grad_A * v` is
``∇(\\mathbf{A} ⋅ \\mathbf{v})`` at fixed ``\\mathbf{v}``. `q` and `m` override
`species`. Potentials follow the SI convention
``\\mathbf{p} = \\gamma m \\mathbf{v} + q \\mathbf{A}`` (no ``1/c`` factor); convert
Gaussian CGS potentials to SI or normalize first.

# Examples
```jldoctest
julia> A(x) = SA[0.0, 1.0e-8 * x[1], 0.0];

julia> p = prepare_canonical(; A, species = Proton);

julia> u0 = TestParticle.velocity_to_canonical(SA[0.0, 0.0, 0.0, 0.0, 1.0, 0.0], p);

julia> prob = TraceCanonicalProblem(u0, (0.0, 1.0), p);

julia> sol = solve(prob, Vern7(); reltol = 1.0e-9, abstol = 1.0e-9);

julia> sol.retcode == TestParticle.ReturnCode.Success
true

julia> isapprox(sol.u[end][5], u0[5]; rtol = 1.0e-9)
true
```
"""
function prepare_canonical(;
        phi = nothing, A = nothing, grad_phi = nothing, grad_A = nothing,
        species = Proton, q = nothing, m = nothing, c = c
    )
    q = @something q species.q
    m = @something m species.m
    return (; q, m, c, pf = PotentialField(; phi, A, grad_phi, grad_A))
end

function PotentialField(; phi = nothing, A = nothing, grad_phi = nothing, grad_A = nothing)
    f_phi, f_A = prepare_field(phi), prepare_field(A)
    return PotentialField(f_phi, f_A, _grad_phi(grad_phi, f_phi), _grad_A(grad_A, f_A))
end

_grad_phi(g, phi) = prepare_field(g)
_grad_phi(::Nothing, ::ZeroField) = ZeroField()
_grad_phi(::Nothing, phi) =
    (x, t) -> SVector{3}(ForwardDiff.gradient(r -> phi(r, t), x))

_grad_A(g, A) = prepare_field(g)
_grad_A(::Nothing, ::ZeroField) = ZeroField()
_grad_A(::Nothing, A) =
    (x, t) -> SMatrix{3, 3}(ForwardDiff.jacobian(r -> A(r, t), x)')
