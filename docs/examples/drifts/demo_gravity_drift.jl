# # Gravity Drift
#
# This example demonstrates a single proton motion under uniform B and gravity fields.

using TestParticle, BorisPushers, StaticArrays
using TestParticle: get_gc
using CairoMakie
CairoMakie.activate!(type = "png") #hide

#!fold Local CairoMakie plotting helpers
function plot_drift_case(sol, title)
    fig = Figure(size = (1200, 600), fontsize = 20)

    ## 1. Left Column: Time Series
    gl_left = fig[1, 1] = GridLayout()
    ax_pos = Axis(gl_left[1, 1], ylabel = "Position [m]", title = title)
    lines!(ax_pos, sol, idxs = (0, 1), label = "x")
    lines!(ax_pos, sol, idxs = (0, 2), label = "y")
    lines!(ax_pos, sol, idxs = (0, 3), label = "z")
    axislegend(ax_pos, position = :lt, framevisible = true, backgroundcolor = (:white, 0.5))
    hidexdecorations!(ax_pos, grid = false)

    ax_vel = Axis(gl_left[2, 1], xlabel = "Time [s]", ylabel = "Velocity [m/s]")
    lines!(ax_vel, sol, idxs = (0, 4), label = "vx")
    lines!(ax_vel, sol, idxs = (0, 5), label = "vy")
    lines!(ax_vel, sol, idxs = (0, 6), label = "vz")
    axislegend(ax_vel, position = :lt, framevisible = true, backgroundcolor = (:white, 0.5))

    linkxaxes!(ax_pos, ax_vel)

    ## 2. Right Column: 3D Trajectory
    ax_3d = Axis3(
        fig[1, 2];
        title = "3D Trajectory", xlabel = "x", ylabel = "y", zlabel = "z", aspect = :data
    )

    gc = xu -> get_gc(xu, sol.prob.p)
    gc_plot(x, y, z, vx, vy, vz) = (gc(SA[x, y, z, vx, vy, vz])...,)

    lines!(
        ax_3d, sol;
        idxs = (1, 2, 3), color = Makie.wong_colors()[1], alpha = 0.5, label = "Particle"
    )
    lines!(
        ax_3d, sol;
        idxs = (gc_plot, 1, 2, 3, 4, 5, 6),
        color = Makie.wong_colors()[2], label = "GC from Orbit"
    )
    axislegend(ax_3d, framevisible = true, backgroundcolor = (:white, 0.5))

    return fig
end
#!endfold

# ## Uniform Fields
#
# We use uniform magnetic and gravity fields and trace a proton.

B(x) = SA[0.0, 1.0e-8, 0.0]
E(x) = SA[0.0, 0.0, 0.0]

## Earth's gravity
F(x) = SA[0.0, 0.0, -Proton.m * 9.8]

## Initial static particle
stateinit = let x0 = [1.0, 0.0, 0.0], v0 = [0.0, 0.0, 0.0]
    [x0..., v0...]
end
## Time span
tspan = (0, 2.0)

param = prepare(; E, B, F, species = Proton)
prob = TraceProblem(stateinit, tspan, param)
sol = solve(prob, MultistepBoris6(; n = 4); dt = 0.02)

#!fold Local CairoMakie plotting
fig = plot_drift_case(sol, "Gravity Drift Case")
nothing #hide
#!endfold

# Interactive browser demo powered by `TestParticle.jl` (`BorisPushers` + `get_gc`) compiled to WebAssembly (`WasmTarget.jl` + `WasmMakie.jl`). Vary gravitational acceleration $g$, magnetic field $B_y$, and initial $v_x$:
#
# ```@raw html
# <WasmMakieDemo name="gravity_drift" />
# ```
