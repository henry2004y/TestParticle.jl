# # Spherical Coordinates
#
# This example demonstrates a single proton motion under a uniform B field defined in
# spherical coordinates following the same values in [Demo: Helix motion](@ref Helix-Motion). The E field is set to zero.

import DisplayAs #hide
import TestParticle as TP
using BorisPushers, StaticArrays
using CairoMakie
CairoMakie.activate!(type = "png") #hide

## Define the magnetic field in spherical coordinates
r = logrange(0.1, 10.0, length = 4)
θ = range(0, π, length = 8)
ϕ = range(0, 2π, length = 8)

B₀ = 1.0e-8 # [nT]
B = zeros(3, length(r), length(θ), length(ϕ))

for (iθ, θ_val) in enumerate(θ)
    sinθ, cosθ = sincos(θ_val)
    B[1, :, iθ, :] .= B₀ * cosθ
    B[2, :, iθ, :] .= -B₀ * sinθ
end

# In TestParticle.jl v0.17, we introduced support for `Meshes.jl` grid geometries: `StructuredGrid`.
# `StructuredGrid` detects whether the coordinates are uniform or non-uniform and selects the appropriate interpolation method.

## Initial condition
stateinit = let x0 = [1.0, 0.0, 0.0], v0 = [0.0, 1.0, 0.1]
    [x0..., v0...]
end
## Time span
tspan = (0, 18)

param = TP.prepare(;
    B = TP.build_interpolator(
        B, (r, θ, ϕ);
        bc = (
            TP.FillExtrap(NaN), TP.FillExtrap(NaN),
            TP.PeriodicBC(; endpoint = :inclusive),
        ), gridtype = TP.StructuredGrid
    ),
    species = TP.Proton
)
prob = TP.TraceProblem(stateinit, tspan, param)
sol = TP.solve(prob, MultistepBoris6(; n = 4); dt = 0.1)

## Visualization
f = Figure(fontsize = 18)
ax = Axis3(
    f[1, 1],
    title = "Helix Trajectory in Spherical B-field",
    xlabel = "x [m]",
    ylabel = "y [m]",
    zlabel = "z [m]",
    aspect = :data
)

lines!(ax, sol, idxs = (1, 2, 3))

f = DisplayAs.PNG(f) #hide
