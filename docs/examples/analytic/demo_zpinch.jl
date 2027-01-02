# # Proton in Z-pinch
#
# This example traces protons in a Z-pinch magnetic configuration.
# The Z-pinch consists of a current flowing along the z-axis, creating an azimuthal magnetic field.
# Reference: [Z-pinch](https://en.wikipedia.org/wiki/Z-pinch)

using TestParticle, BorisPushers, StaticArrays
import TestParticle as TP
import Magnetostatics as MS
using CairoMakie
CairoMakie.activate!(type = "png") #hide

### Initialize Field

## Z-pinch parameters
const I_current = 1.0e6 # Current [A]
const a_wire = 0.1 # Radius of the wire [m]

getB(xu) = MS.getB_zpinch(xu[1], xu[2], xu[3], I_current, a_wire)

### Initialize Particles

## Protons
const m = Proton.m
const q = Proton.q
const c = TP.c

## Initial state
## Position inside the wire to see internal behavior, or outside.
## Let's put one outside and one inside.
r0_in = [0.05, 0.0, 0.0]
v0_in = [0.0, 2.0e5, 1.0e5] # Spiral

r0_out = [0.2, 0.0, 0.0]
v0_out = [0.0, 1.0e6, 1.0e5] # Drift

stateinit_in = [r0_in..., v0_in...]
stateinit_out = [r0_out..., v0_out...]

param = prepare(; B = getB, species = Proton)
tspan = (0.0, 1.0e-5)

prob_in = TraceProblem(stateinit_in, tspan, param)
prob_out = TraceProblem(stateinit_out, tspan, param)

alg = AdaptiveMultistepBoris{6}(; n = 4, safety = 0.05)
sol_in = solve(prob_in, alg; saveat = 1.0e-8)
sol_out = solve(prob_out, alg; saveat = 1.0e-8);

#!fold Local CairoMakie plotting
f = Figure(fontsize = 18)
ax = Axis3(
    f[1, 1],
    title = "Proton Trajectories in Z-pinch",
    xlabel = "x [m]",
    ylabel = "y [m]",
    zlabel = "z [m]",
    aspect = :data,
    limits = (-0.2, 0.2, -0.2, 0.2, -0.1, 0.6)
)

lines!(ax, sol_in, idxs = (1, 2, 3), label = "Inside (r < a)", color = :blue)
lines!(ax, sol_out, idxs = (1, 2, 3), label = "Outside (r > a)", color = :red)

## Plot the wire boundary
θ = range(0, 2π, length = 100)
zw = range(0.0, 0.5, length = 2)
x_wire = a_wire .* cos.(θ)
y_wire = a_wire .* sin.(θ)

## Wire cylinder visualization (wireframe)
lines!(ax, x_wire, y_wire, fill(zw[1], length(θ)), color = (:gray, 0.5))
lines!(ax, x_wire, y_wire, fill(zw[2], length(θ)), color = (:gray, 0.5))
## Vertical lines for wire
for i in 1:10:100
    lines!(
        ax, [x_wire[i], x_wire[i]], [y_wire[i], y_wire[i]],
        [zw[1], zw[2]], color = (:gray, 0.3)
    )
end

axislegend(ax, backgroundcolor = :transparent)

nothing #hide
#!endfold

# Interactive 3D browser demo powered by `TestParticle.jl` (`BorisPushers`) and `Magnetostatics.getB_zpinch` compiled to WebAssembly (`WasmTarget.jl` + `WasmMakie.jl`). Vary pinch current $I$, wire radius $a$, and launch velocities:
#
# ```@raw html
# <WasmMakieDemo name="zpinch" />
# ```
