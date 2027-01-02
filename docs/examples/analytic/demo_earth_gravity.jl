# # Earth Gravity
#
# This example demonstrates tracing a proton motion with only an Earth-like gravity field provided in the external field F.

import DisplayAs #hide
using TestParticle
using TestParticle: generate_sphere
using OrdinaryDiffEq
using StaticArrays
using LinearAlgebra
using CairoMakie
CairoMakie.activate!(type = "png") #hide

## Constants
const G = 6.6743e-11 # [m^3 kg^-1 s^-2]
const M = 5.972e24    # [kg]
const Rₑ = TestParticle.Rₑ

## Analytic fields
B(x) = SA[0.0, 0.0, 0.0]
E(x) = SA[0.0, 0.0, 0.0]

## Earth's gravity
function F(x)
    r = SA[x[1], x[2], x[3]]
    rmag = @views norm(r)
    return -G * M * Proton.m / rmag^3 * r
end

## Initial static particle
## Start with a location in the equatorial plane and circular motion-like velocity.
r0 = 2Rₑ
v0 = sqrt(G * M / r0)
stateinit = let x0 = [r0, 0.0, 0.0], v0 = [0.0, v0, 0.0]
    [x0..., v0...]
end

## Time span
## Orbital period T = 2π * sqrt(r^3 / GM)
T_orbit = 2π * sqrt(r0^3 / (G * M))
tspan = (0, 2T_orbit)

param = prepare(; E, B, F, species = Proton)
prob = ODEProblem(trace!, stateinit, tspan, param)
## High accuracy is needed for conservation of energy and angular momentum over long periods,
## though for 2 orbits default tolerances might be acceptable.
sol = solve(prob, Vern9())

#!fold Plotting code
f = Figure(size = (800, 800))
ax = Axis3(
    f[1, 1],
    title = "Proton in Earth Gravity (No EM field)",
    xlabel = "X [Re]", ylabel = "Y [Re]", zlabel = "Z [Re]",
    aspect = :data
)

## Draw Earth
## A simple sphere at the origin
x_sphere, y_sphere, z_sphere = generate_sphere(50, 50, Rₑ)

surface!(
    ax, x_sphere ./ Rₑ, y_sphere ./ Rₑ, z_sphere ./ Rₑ,
    colormap = (:turbo, 0.5), shading = true, transparency = true
)

## Plot trajectory
lines!(
    ax, sol[1, :] ./ Rₑ, sol[2, :] ./ Rₑ, sol[3, :] ./ Rₑ,
    color = :orangered, linewidth = 2, label = "Trajectory"
)

f = DisplayAs.PNG(f) #hide
#!endfold

# If we use `lines!(ax, sol, idxs=(1,2,3))`, interpolation will automatically be used.
# However, there is currently a bug in Makie for `scale!` on the axis.
