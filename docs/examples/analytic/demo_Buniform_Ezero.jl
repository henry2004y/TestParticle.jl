# # Helix Motion
#
# This example demonstrates a single proton motion under a uniform B field.
# The E field is assumed to be zero such that there is no particle acceleration.

import DisplayAs #hide
using TestParticle, BorisPushers, StaticArrays
using CairoMakie
CairoMakie.activate!(type = "png") #hide

uniform_B(x) = SA[0.0, 0.0, 1.0e-8]

## Initial condition
stateinit = let x0 = [1.0, 0, 0], v0 = [0.0, 1.0, 0.1]
    [x0..., v0...]
end
## Time span
tspan = (0, 18)

param = prepare(; B = uniform_B, species = Proton)
prob = TraceProblem(stateinit, tspan, param)
sol = solve(prob, MultistepBoris6(; n = 4); dt = 0.1)

## Visualization
f = Figure(fontsize = 18)
ax = Axis3(
    f[1, 1],
    title = "Helix Trajectory",
    xlabel = "x [m]",
    ylabel = "y [m]",
    zlabel = "z [m]",
    aspect = :data
)

lines!(ax, sol, idxs = (1, 2, 3))

f = DisplayAs.PNG(f) #hide
