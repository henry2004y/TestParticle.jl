# # Proton and Electron
#
# This example demonstrates tracing a single proton and electron motion under a uniform B field in real physical parameters. The E field is assumed to be zero such that there is no particle acceleration.
# Due to the fact that ``m_p / m_e \doteq 1836``, the proton gyro-radius is 1800 times larger than the electron, if they start with the same velocity as in this case. In more common cases we would compare electrons and protons with the same energy, and their gyro-radii differ by a factor of ``\sqrt{m_p/m_e} \sim 40``.

import DisplayAs #hide
using TestParticle, BorisPushers
using CairoMakie
CairoMakie.activate!(type = "png") #hide

### Initialize grid and field
x = range(-10, 10, length = 15)
y = range(-10, 10, length = 20)
z = range(-10, 10, length = 25)

B = fill(0.0, 3, length(x), length(y), length(z)) # [T]
E = fill(0.0, 3, length(x), length(y), length(z)) # [V/m]
B[3, :, :, :] .= 1.0e-11
E[3, :, :, :] .= 5.0e-13

### Initialize particles
stateinit = let
    x0 = [0.0, 0.0, 0.0] # initial position, [m]
    u0 = [1.0, 0.0, 0.0] # initial velocity, [m/s]
    [x0..., u0...]
end
param_electron = prepare(;
    E = build_interpolator(E, (x, y, z); bc = TestParticle.FillExtrap(NaN)),
    B = build_interpolator(B, (x, y, z); bc = TestParticle.FillExtrap(NaN)),
    species = Electron
)
tspan_electron = (0.0, 15.0)

param_proton = prepare(;
    E = build_interpolator(E, (x, y, z); bc = TestParticle.FillExtrap(NaN)),
    B = build_interpolator(B, (x, y, z); bc = TestParticle.FillExtrap(NaN)),
    species = Proton
)
tspan_proton = (0.0, 10.0)

### Solve for the trajectories
prob_e = TraceProblem(stateinit, tspan_electron, param_electron)
prob_p = TraceProblem(stateinit, tspan_proton, param_proton)

sol_e = solve(prob_e, MultistepBoris6(; n = 4); dt = 0.05)
sol_p = solve(prob_p, MultistepBoris6(; n = 4); dt = 0.05)

### Visualization
f = Figure(fontsize = 18)
ax = Axis3(
    f[1, 1],
    title = "Electron and Ion Trajectories",
    xlabel = "x [m]",
    ylabel = "y [m]",
    zlabel = "z [m]",
    aspect = :data
)
lines!(ax, sol_e, idxs = (1, 2, 3), color = :tomato, label = "electron")
lines!(ax, sol_p, idxs = (1, 2, 3), color = :deepskyblue3, label = "proton")

axislegend()

f = DisplayAs.PNG(f) #hide
