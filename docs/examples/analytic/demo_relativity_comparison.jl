# # Relativistic vs Non-relativistic Tracing
#
# This example compares the particle trajectories of `trace!` (non-relativistic)
# and relativistic (`RelativisticOrbit`) equations.
# We demonstrate three cases:
# 1. Uniform magnetic field (Cyclotron motion)
# 2. Uniform ExB field (ExB drift)
# 3. Force-free relativistic ExB beam (Boris vs Vay vs Higuera-Cary)
#
# Relativistic effects become significant when the particle velocity approaches the speed of light $c$.
# In the relativistic regime, the mass increases by a factor of $\gamma = 1/\sqrt{1-v^2/c^2}$,
# leading to a larger gyroradius and different drift velocities compared to the classical prediction.

import DisplayAs #hide
using TestParticle
using BorisPushers
using StaticArrays
using CairoMakie

CairoMakie.activate!(type = "png") #hide

# ## Case 1: Pure Magnetic Field (Cyclotron Motion)
#
# We trace protons in a uniform magnetic field $B_z$ with varying initial velocities.
# Relativistic theory predicts a gyroradius $r_L = \gamma m v / (q B)$ and gyrofrequency $\Omega = q B / (\gamma m)$.
# Non-relativistic theory predicts $r_L = m v / (q B)$ and $\Omega = q B / m$.

# ### Field and Particle Setup

const B0 = 1.0 # [T]
getB1(x) = SA[0.0, 0.0, B0]

m = Proton.m
q = Proton.q
c = TestParticle.c

param = prepare(; B = getB1, species = Proton);

# Initial velocities to test: 10%, 50%, and 90% of speed of light
rats = [0.1, 0.5, 0.9]
v_ratios = [rat * c for rat in rats]
labels = ["0.1c", "0.5c", "0.9c"]
colors = [:darkcyan, :orange, :red];

# Time span: enough for a few gyro-periods.
# Using the non-relativistic cyclotron period as a baseline reference.
Ω_non = q * B0 / m
T_non = 2π / Ω_non
tspan = (0.0, 4 * T_non);

# ### Simulation and Plotting

#!fold Plotting code
f1 = Figure(size = (600, 600), fontsize = 20)
ax1 = Axis(
    f1[1, 1],
    title = "Trajectory comparison (XY plane)",
    xlabel = "x [m]", ylabel = "y [m]", aspect = DataAspect()
)

dt_cmp = T_non / 40
for (i, v_mag) in enumerate(v_ratios)
    ## Let's start at same point (0,0,0) with v in x-dir.
    r0 = [0.0, 0.0, 0.0]
    v0 = [v_mag, 0.0, 0.0]

    ## Non-relativistic initial state: [r, v]
    u0_non = [r0..., v0...]
    prob_non = TraceProblem(u0_non, tspan, param)
    sol_non = solve(prob_non, MultistepBoris6(; n = 4); dt = dt_cmp)

    ## Relativistic initial state: [r, γv]
    γ = 1 / sqrt(1 - (v_mag / c)^2)
    u0_rel = [r0..., (γ * v0)...]
    prob_rel = TraceProblem{RelativisticOrbit}(u0_rel, tspan, param)
    sol_rel = solve(prob_rel, HigueraCary(); dt = dt_cmp)

    ## Plot
    lines!(
        ax1, sol_non; idxs = (1, 2), linestyle = :dash,
        color = colors[i], label = "Non-rel $(labels[i])"
    )
    lines!(
        ax1, sol_rel; idxs = (1, 2), linestyle = :solid,
        color = colors[i], label = "Rel $(labels[i])"
    )
end

axislegend(ax1; position = :rt, backgroundcolor = :transparent)

f1 = DisplayAs.PNG(f1) #hide
#!endfold

# Observation:
# At 0.1c, the dashed and solid lines almost overlap.
# At 0.9c, the relativistic trajectory (solid) has a significantly larger radius,
# consistent with the factor of γ ≈ 2.29 increase in effective mass.

# ## Case 2: ExB Drift
#
# We add a uniform electric field $E_y$.
# The drift velocity is given by $\mathbf{v}_E = \frac{\mathbf{E} \times \mathbf{B}}{B^2}$.
# However, relativistic drift must satisfy $E < cB$ (or strictly speaking, in the drift frame).
# The relativistic drift velocity matches the non-relativistic form $\mathbf{v}_E = \frac{\mathbf{E} \times \mathbf{B}}{B^2}$
# *only if* we consider the cross-field velocity. But the particle mass dilation affects the gyroradius
# superimposed on this drift.
# Actually, there is a relativistic limit where if $E/B > c$, the particle is accelerated continuously.
# We will choose $E$ such that $E/B < c$.

const E0 = 0.5 * c * B0 # strong electric field, v_drift = 0.5c
getB2(x) = SA[0.0, 0.0, B0]
getE2(x) = SA[0.0, E0, 0.0]

param2 = prepare(; E = getE2, B = getB2, species = Proton);

# Test with a single high initial velocity perpendicular to drift to see the cycloid differences.
# Starting from rest:
# Non-relativistic: cycloid with peak velocity 2*v_drift.
# Relativistic: should also drift but with different dynamics.

v_init_mag = 0.0 # start from rest
r0 = [0.0, 0.0, 0.0]
v0 = [0.0, v_init_mag, 0.0];

# Non-relativistic
u0_non = [r0..., v0...]
prob_non_drift = TraceProblem(u0_non, tspan, param2)
sol_non_drift = solve(prob_non_drift, MultistepBoris6(; n = 4); dt = dt_cmp);

# Relativistic
# if v=0, γ=1
u0_rel = [r0..., v0...]
prob_rel_drift = TraceProblem{RelativisticOrbit}(u0_rel, tspan, param2)
sol_rel_drift = solve(prob_rel_drift, HigueraCary(); dt = dt_cmp);

# Trajectory comparison

#!fold Plotting code
f2 = Figure(size = (1000, 300), fontsize = 20)
ax2 = Axis(
    f2[1, 1],
    title = "ExB Drift comparison (XY plane)",
    xlabel = "x [m]", ylabel = "y [m]", aspect = DataAspect()
)

lines!(
    ax2, sol_non_drift; idxs = (1, 2), linestyle = :dash,
    color = :darkcyan, label = "Non-rel drift"
)
lines!(
    ax2, sol_rel_drift; idxs = (1, 2), linestyle = :solid,
    color = :darkorange, label = "Rel drift"
)

axislegend(ax2; position = :rb, backgroundcolor = :transparent)

f2 = DisplayAs.PNG(f2) #hide
#!endfold

# ## Case 3: Relativistic Pusher Comparison (Boris vs Vay vs Higuera-Cary)
#
# When tracing a fast beam across perpendicular $\mathbf{E}$ and $\mathbf{B}$ fields such that
# $\mathbf{E} + \mathbf{v}_0 \times \mathbf{B} = \mathbf{0}$, the exact Lorentz force vanishes
# and the particle should move in a straight line at constant velocity. With a large time step,
# the standard relativistic `Boris()` scheme introduces a slight phase mismatch between the
# electric acceleration and the magnetic rotation, generating spurious transverse motion,
# whereas `Vay()` and `HigueraCary()` cancel the crossed-field forces exactly.

const v_beam = 0.9 * c
getB3(x) = SA[0.0, 0.0, B0]
getE3(x) = SA[0.0, v_beam * B0, 0.0]

param3 = prepare(; E = getE3, B = getB3, species = Proton)
γ_beam = 1 / sqrt(1 - (v_beam / c)^2)
u0_beam = [0.0, 0.0, 0.0, γ_beam * v_beam, 0.0, 0.0]

dt_rel = T_non / 5
tspan_beam = (0.0, 10 * T_non)
prob_beam = TraceProblem{RelativisticOrbit}(u0_beam, tspan_beam, param3)

sol_boris_rel = solve(prob_beam, Boris(); dt = dt_rel)
sol_vay_rel = solve(prob_beam, Vay(); dt = dt_rel)
sol_hc_rel = solve(prob_beam, HigueraCary(); dt = dt_rel);

# Extract the transverse velocity error $|v_y| / c$ from the relativistic momentum state $\mathbf{u} = \gamma\mathbf{v}$:
function transverse_speed_error(sol, c)
    return map(sol.u) do state
        ux, uy, uz = state[4], state[5], state[6]
        γ = hypot(ux, uy, uz, c) / c
        return max(abs(uy / γ) / c, 1.0e-16)
    end
end

#!fold Plotting code
f3 = Figure(size = (800, 400), fontsize = 20)
ax3 = Axis(
    f3[1, 1];
    title = "Force-free relativistic E×B beam (v = 0.9c)",
    xlabel = "t / T_non",
    ylabel = "|v_y| / c",
    yscale = log10
)

lines!(
    ax3, sol_boris_rel.t ./ T_non, transverse_speed_error(sol_boris_rel, c);
    color = :crimson, linewidth = 2, label = "Boris"
)
lines!(
    ax3, sol_vay_rel.t ./ T_non, transverse_speed_error(sol_vay_rel, c);
    color = :darkcyan, linewidth = 2, label = "Vay"
)
lines!(
    ax3, sol_hc_rel.t ./ T_non, transverse_speed_error(sol_hc_rel, c);
    color = :darkorange, linestyle = :dash, linewidth = 2, label = "HigueraCary"
)

axislegend(ax3; position = :rc, backgroundcolor = :transparent)

f3 = DisplayAs.PNG(f3) #hide
#!endfold

# **Choosing a relativistic solver:**
#
# * **`HigueraCary()`** (or `AdaptiveHigueraCary()`): Recommended general default for relativistic $\mathbf{E}$ and $\mathbf{B}$ fields—volume-preserving, energy-conserving in pure $\mathbf{B}$, and exact for force-free $\mathbf{E} \times \mathbf{B}$ drift.
# * **`Vay()`** (or `AdaptiveVay()`): Well suited for ultra-relativistic beams and strong $\mathbf{E} \times \mathbf{B}$ cancellation.
# * **`Boris()` / `MultistepBoris6(; n = 4)`**: Best when $\mathbf{E} \approx \mathbf{0}$ and pure-magnetic gyrophase accuracy or minimum per-step cost is the priority.

# ## Summary
#
# * **Case 1**: Relativistic particles have larger gyroradii due to the relativistic factor $\gamma$.
# * **Case 2**: Under strong electric fields, relativistic kinematics limit the velocity to $c$,
#   whereas non-relativistic dynamics would predict velocities exceeding $c$ (if $E/B$ is large enough or during the gyro-phase).
# * **Case 3**: In force-free crossed fields ($\mathbf{E} + \mathbf{v}_0 \times \mathbf{B} = \mathbf{0}$), `Vay()` and `HigueraCary()` maintain machine-precision cancellation while `Boris()` develops spurious transverse velocity at finite $\Delta t$.
