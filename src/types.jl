abstract type AbstractField{itd} <: Function end

"""
    FullOrbit, RelativisticOrbit, Canonical, RelativisticCanonical,
    GuidingCenter, RelativisticGuidingCenter

Model of a [`TraceProblem`](@ref): the equations that its state `u0` and parameters `p`
follow, and thereby the solvers and diagnostics that apply to it. `RelativisticOrbit`
states hold `γv` in place of `v`, and `RelativisticGuidingCenter` states hold `γv∥` in
place of `v∥`.
"""
struct FullOrbit end

"""
    RelativisticOrbit

Relativistic full-orbit model for [`TraceProblem`](@ref) with state `[x..., (γv)...]` and
parameters from [`prepare`](@ref). See [`FullOrbit`](@ref) for the non-relativistic model.
"""
struct RelativisticOrbit end

"""
    Canonical

Non-relativistic canonical Hamiltonian model for [`TraceProblem`](@ref) (aliased as
[`TraceCanonicalProblem`](@ref)) with state `[x..., p...]` and parameters from
[`prepare_canonical`](@ref).
"""
struct Canonical end

"""
    RelativisticCanonical

Relativistic canonical Hamiltonian model for [`TraceProblem`](@ref) with state
`[x..., p...]` and parameters from [`prepare_canonical`](@ref).
"""
struct RelativisticCanonical end

"""
    GuidingCenter

Non-relativistic guiding-center model for [`TraceProblem`](@ref) (aliased as
[`TraceGCProblem`](@ref)) with state `[X..., v∥, μ]` (or a full-orbit state converted at
`tspan[1]`) and parameters from [`prepare`](@ref).
"""
struct GuidingCenter end

"""
    RelativisticGuidingCenter

Relativistic guiding-center model for [`TraceProblem`](@ref) with state `[X..., γv∥, μ]`
(or a full-orbit relativistic state converted at `tspan[1]`) and parameters from
[`prepare`](@ref).
"""
struct RelativisticGuidingCenter end

struct TraceProblem{M, uType, tType, isinplace, P, F <: AbstractODEFunction, PF} <:
    AbstractODEProblem{uType, tType, isinplace}
    f::F
    u0::uType
    tspan::tType
    p::P
    "function for setting initial conditions"
    prob_func::PF
end

"""
    TraceCanonicalProblem(u0, tspan, p; prob_func)

[`TraceProblem`](@ref) in canonical coordinates: `u0 = [x..., p...]` and `p = (; q, m, c, pf)`
from [`prepare_canonical`](@ref). The relativistic variant is
`TraceProblem{RelativisticCanonical}`.
"""
const TraceCanonicalProblem = TraceProblem{Canonical}

"""
    TraceGCProblem(u0, tspan, p; prob_func)

[`TraceProblem`](@ref) of a guiding center with `p` from [`prepare`](@ref) without `F`.
`u0` is the guiding-center state `[X..., vpar, μ]` or a full-orbit state `[x..., v...]`,
converted by [`full_to_gc`](@ref) at `tspan[1]`; the same holds for `u0` set by `prob_func`.
The relativistic variant is `TraceProblem{RelativisticGuidingCenter}`, which takes
`[X..., γvpar, μ]` or `[x..., (γv)...]`.
"""
const TraceGCProblem = TraceProblem{GuidingCenter}

# SciML solvers read the problem-level solver keywords from `kwargs`; there are none.
Base.propertynames(::TraceProblem) = (:f, :u0, :tspan, :p, :prob_func, :kwargs)

function Base.getproperty(prob::TraceProblem, sym::Symbol)
    sym === :kwargs && return (;)
    return getfield(prob, sym)
end

"""
    PotentialField{TP, TA, TGP, TGA}

Scalar potential `phi`, vector potential `A` and their gradients `grad_phi` and `grad_A`:
the field `pf` of the parameters from [`prepare_canonical`](@ref).
"""
struct PotentialField{TP, TA, TGP, TGA}
    phi::TP
    A::TA
    grad_phi::TGP
    grad_A::TGA
end

# Meshes.jl grid types dummy stubs used at API boundary
"""
    CartesianGrid

Dispatch tag for uniform Cartesian grids in [`build_interpolator`](@ref), forwarded from
`Meshes.CartesianGrid` when `Meshes.jl` is loaded.
"""
abstract type CartesianGrid end

"""
    RectilinearGrid

Dispatch tag for rectilinear grids in [`build_interpolator`](@ref), forwarded from
`Meshes.RectilinearGrid` when `Meshes.jl` is loaded.
"""
abstract type RectilinearGrid end

"""
    StructuredGrid

Dispatch tag for spherical `(r, θ, ϕ)` grids in [`build_interpolator`](@ref) (with
`r >= 0`, colatitude `θ ∈ [0, π]`, `2π`-periodic longitude `ϕ ∈ [0, 2π]`, and spherical
vector components converted to Cartesian on evaluation), forwarded from
`Meshes.StructuredGrid` when `Meshes.jl` is loaded.
"""
abstract type StructuredGrid end
