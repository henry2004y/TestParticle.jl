# # [Charged-Neutral Collisions](@id neutral-collisions)
#
# `TestParticle.jl` models collisions between traced particles and prescribed background
# media via symmetric EM-BAOAB operator splitting inside [`Boris`](@ref Boris-Pusher) and
# [`OpticalDepthBoris`](@ref): each electromagnetic push is interleaved with a stochastic
# collision update at the step midpoint.
#
# This walkthrough showcases **charged-neutral Monte Carlo collisions (MCC)** in three
# progressive stages:
#
# 1. **Single-particle ion-neutral MCC** in a uniform magnetic field: elastic scattering,
#    threshold excitation, ionization with secondary-electron sampling, and resonant charge
#    exchange, logged with
#    [`CollisionEventRecorder`](@ref TestParticle.CollisionEventRecorder).
# 2. **Dynamic charge-state cycling** (``\mathrm{H}^+ \leftrightarrow \mathrm{H}^0``):
#    electron capture and stripping with
#    [`ChargeStateCollision`](@ref TestParticle.ChargeStateCollision),
#    [`TabulatedCrossSection`](@ref TestParticle.TabulatedCrossSection), and adaptive
#    gyroperiod / optical-depth stepping via [`OpticalDepthBoris`](@ref), verified against
#    the analytical two-state equilibrium.
# 3. **Stratified planetary neutral-shell ensemble**: energetic proton precipitation into a
#    two-species Mars-like thermosphere modeled with
#    [Exosphere.jl](https://github.com/JuliaSpacePhysics/Exosphere.jl) (`ExosphereModel`,
#    `NeutralSpecies`, `NeutralPopulation`, `ExponentialProfile`, `OpticalDepth`) and wired
#    into [`NeutralAtmosphere`](@ref TestParticle.NeutralAtmosphere),
#    [`PhotoionizationTransition`](@ref TestParticle.PhotoionizationTransition), and
#    [`AbsorbingShell`](@ref TestParticle.AbsorbingShell) using
#    [`trace_boris_collisional!`](@ref TestParticle.trace_boris_collisional!),
#    [`RadialDepositionHistogram`](@ref TestParticle.RadialDepositionHistogram), and
#    [`ExitFate`](@ref TestParticle.ExitFate) diagnostics.

import DisplayAs #hide
using TestParticle, StaticArrays
using BorisPushers
using Exosphere
import TestParticle as TP
using TestParticle: eV, get_gyroperiod, get_gyroradius
using LinearAlgebra: norm
using Statistics: mean
using Printf, Markdown
using CairoMakie
CairoMakie.activate!(; type = "png") #hide

# ## Stage 1: Single-Particle Ion-Neutral MCC in a Uniform Magnetic Field
#
# We launch a ``400\,\mathrm{eV}`` proton at ``60^\circ`` pitch angle into a uniform
# ``B = 1\,\mathrm{mT}`` magnetic field filled with atomic hydrogen gas
# (``n_n = 1.0\times 10^{18}\,\mathrm{m}^{-3}``, ``T_n = 1000\,\mathrm{K}``).
# Four reaction channels compete under an
# [`MCCCollision`](@ref TestParticle.MCCCollision) operator with
# Skullerud/Vahedi–Surendra null-collision thinning (`ν_max`):
#
# - **Elastic scattering** ([`ElasticCollision`](@ref TestParticle.ElasticCollision)) with a
#   constant cross section and forward-peaked
#   [`ScreenedRutherfordScattering`](@ref TestParticle.ScreenedRutherfordScattering).
# - **Excitation** ([`ExcitationCollision`](@ref TestParticle.ExcitationCollision)) with a
#   [`PowerLawCrossSection`](@ref TestParticle.PowerLawCrossSection) above
#   ``10.2\,\mathrm{eV}`` and
#   [`IsotropicScattering`](@ref TestParticle.IsotropicScattering).
# - **Ionization** ([`IonizationCollision`](@ref TestParticle.IonizationCollision)) above
#   ``13.6\,\mathrm{eV}`` with secondary electron energy sampled from
#   [`OpalSecondaryEnergy`](@ref TestParticle.OpalSecondaryEnergy).
# - **Resonant charge exchange**
#   ([`ChargeExchangeCollision`](@ref TestParticle.ChargeExchangeCollision)), replacing the
#   fast ion velocity with a cold thermal neutral velocity.

const B0_MAG = 1.0e-3
uniform_B(r, t) = SA[0.0, 0.0, B0_MAG]
param1 = prepare(; B = uniform_B, species = Proton)
T_g = get_gyroperiod(B0_MAG; species = Proton)

E0_1 = 400.0 * eV
v0_1 = sqrt(2 * E0_1 / Proton.m)
α0_1 = deg2rad(60.0)
u0_1 = SA[0.0, 0.0, 0.0, v0_1 * sin(α0_1), 0.0, v0_1 * cos(α0_1)]

n_H = 1.0e18
T_H = 1000.0
bg_H = TP.BackgroundNeutral(Proton.m, n_H, T_H)

ch_el = TP.ElasticCollision(
    TP.ConstantCrossSection(3.0e-20);
    scattering = TP.ScreenedRutherfordScattering(0.08),
)
ch_ex = TP.ExcitationCollision(
    TP.PowerLawCrossSection(
        4.0e-20, 100.0 * eV, -0.25; E_min = 10.2 * eV, σ_max = 8.0e-20,
    ),
    10.2 * eV;
    scattering = TP.IsotropicScattering(),
)
ch_iz = TP.IonizationCollision(
    TP.PowerLawCrossSection(4.5e-20, 100.0 * eV, -0.2; E_min = 13.6 * eV, σ_max = 9.0e-20),
    13.6 * eV;
    secondary = TP.OpalSecondaryEnergy(10.0 * eV),
    scattering = TP.IsotropicScattering(),
)
ch_cx = TP.ChargeExchangeCollision(TP.ConstantCrossSection(1.2e-20))

vth_H = sqrt(3 * bg_H.kB * T_H / Proton.m)
ν_max_1 = n_H * (3.0e-20 + 8.0e-20 + 9.0e-20 + 1.2e-20) * (v0_1 + 6 * vth_H)
mcc1 = TP.MCCCollision(bg_H, ch_el, ch_ex, ch_iz, ch_cx; ν_max = ν_max_1)

rec1 = TP.CollisionEventRecorder(Float64)
prob1 = TraceProblem(u0_1, (0.0, 20.0 * T_g), param1)
sol1 = solve(prob1, Boris(); dt = T_g / 40, collisions = mcc1, seed = 9, recorder = rec1);

# Each discrete collision is stored in `rec1.events` as a
# [`CollisionEvent`](@ref TestParticle.CollisionEvent) carrying the timestamp, position,
# pre-/post-collision velocities, lab-frame energy loss `ΔE`, secondary-electron energy
# `E_sec`, and [`ReactionKind`](@ref TestParticle.ReactionKind).

#!fold Helper utilities
function summarize_events(events::AbstractVector{<:TP.CollisionEvent})
    kinds = (
        (TP.REACTION_ELASTIC, "Elastic"),
        (TP.REACTION_EXCITATION, "Excitation"),
        (TP.REACTION_IONIZATION, "Ionization"),
        (TP.REACTION_CHARGE_EXCHANGE, "Charge exchange"),
    )
    io = IOBuffer()
    println(io, "| Reaction | Count | Mean ΔE [eV] | Mean E_sec [eV] |")
    println(io, "| :--- | ---: | ---: | ---: |")
    for (k, name) in kinds
        ev_k = filter(e -> e.kind == k, events)
        n_k = length(ev_k)
        mean_dE = n_k > 0 ? mean(e -> e.ΔE / eV, ev_k) : 0.0
        mean_Esec = n_k > 0 ? mean(e -> e.E_sec / eV, ev_k) : 0.0
        @printf(io, "| %s | %d | %.2f | %.2f |\n", name, n_k, mean_dE, mean_Esec)
    end
    return Markdown.parse(String(take!(io)))
end
#!endfold

summarize_events(rec1.events) #hide

# We visualize the transverse ``(x, y)`` orbit together with the kinetic energy and pitch
# angle time series, marking each collision event by reaction type.

wc = Makie.wong_colors()
kind_style = Dict(
    TP.REACTION_ELASTIC => (label = "Elastic", color = wc[1], marker = :circle),
    TP.REACTION_EXCITATION => (label = "Excitation", color = wc[2], marker = :utriangle),
    TP.REACTION_IONIZATION => (label = "Ionization", color = wc[3], marker = :diamond),
    TP.REACTION_CHARGE_EXCHANGE => (
        label = "Charge exchange", color = wc[6], marker = :star5,
    ),
)

xs1 = [u[1] for u in sol1.u]
ys1 = [u[2] for u in sol1.u]
t1_norm = sol1.t ./ T_g
E1_eV = [0.5 * Proton.m * (u[4]^2 + u[5]^2 + u[6]^2) / eV for u in sol1.u]
pitch1 = [rad2deg(acos(clamp(u[6] / norm(u[4:6]), -1.0, 1.0))) for u in sol1.u]

#!fold Plotting code
f1 = Figure(; size = (1020, 520), fontsize = 16)
ax1_xy = Axis(
    f1[1:2, 1];
    title = "(a) Transverse orbit (x–y)",
    xlabel = "x [m]",
    ylabel = "y [m]",
    aspect = DataAspect(),
    limits = ((-2.8, 2.8), (-6.4, 0.6)),
)
lines!(ax1_xy, xs1, ys1; color = (:gray35, 0.8), linewidth = 1.6, label = "Trajectory")
scatter!(
    ax1_xy, [xs1[1]], [ys1[1]];
    color = :black, marker = :rect, markersize = 10, label = "Start",
)

ax1_E = Axis(
    f1[1, 2];
    title = "(b) Kinetic energy evolution",
    ylabel = "E [eV]",
    xticklabelsvisible = false,
)
lines!(ax1_E, t1_norm, E1_eV; color = :black, linewidth = 1.8)

ax1_α = Axis(
    f1[2, 2];
    title = "(c) Pitch-angle scattering",
    xlabel = L"t / T_g",
    ylabel = "Pitch angle [deg]",
)
lines!(ax1_α, t1_norm, pitch1; color = :black, linewidth = 1.8)
linkxaxes!(ax1_E, ax1_α)

for (k, st) in kind_style
    ev_k = filter(e -> e.kind == k, rec1.events)
    isempty(ev_k) && continue
    tx = [e.t / T_g for e in ev_k]
    ex = [e.r[1] for e in ev_k]
    ey = [e.r[2] for e in ev_k]
    E_aft = [0.5 * Proton.m * sum(abs2, e.v_after) / eV for e in ev_k]
    α_aft = [
        rad2deg(acos(clamp(e.v_after[3] / norm(e.v_after), -1.0, 1.0))) for e in ev_k
    ]
    ms = k == TP.REACTION_CHARGE_EXCHANGE ? 14 : 10
    scatter!(
        ax1_xy, ex, ey;
        color = st.color, marker = st.marker, markersize = ms, label = st.label,
    )
    scatter!(ax1_E, tx, E_aft; color = st.color, marker = st.marker, markersize = ms)
    scatter!(ax1_α, tx, α_aft; color = st.color, marker = st.marker, markersize = ms)
end

axislegend(
    ax1_xy;
    position = :lb, nbanks = 2, backgroundcolor = (:white, 0.9), labelsize = 13,
)
colsize!(f1.layout, 1, Relative(0.46))

f1 = DisplayAs.PNG(f1) #hide
#!endfold

# Notice how every elastic, excitation, and ionization collision shifts the proton's
# guiding center and pitch angle while cooling it from ``400\,\mathrm{eV}`` down to a few
# eV, before charge exchange replaces it with a ``\sim 0.1\,\mathrm{eV}`` thermal proton
# whose gyroradius collapses to sub-decimeter scale.

# ## Stage 2: Dynamic Charge-State Cycling (`H⁺ ↔ H⁰`) and `OpticalDepthBoris`
#
# Energetic ions precipitating through a magnetized neutral gas frequently capture an
# electron ([`ElectronCaptureCollision`](@ref TestParticle.ElectronCaptureCollision)) to
# become energetic neutral atoms (ENAs, `q_state == 0`), travel along straight ballistic
# chords across magnetic field lines, and later strip an electron
# ([`ElectronStrippingCollision`](@ref TestParticle.ElectronStrippingCollision)) back into
# ions (`q_state == 1`).
#
# [`ChargeStateCollision`](@ref TestParticle.ChargeStateCollision) dispatches between
# per-state collision models using the tracked integer charge-state multiplier, while
# [`OpticalDepthBoris`](@ref) automatically bounds each substep by both the local
# gyroperiod fraction (`safety`) and the local collisional optical depth
# (`max_optical_depth`):
#
# ```math
# \Delta t = \min\!\left(
#     \Delta t_{\max},\;
#     \frac{2\pi\,\text{safety}}{|q_{\mathrm{eff}} B / m|},\;
#     \frac{\text{max\_optical\_depth}}{\nu_{\mathrm{est}}}
# \right).
# ```
#
# When neutralized (`q_state == 0`), the gyrofrequency vanishes (`|q_eff B / m| = 0`), so
# `OpticalDepthBoris` immediately expands its step size to the ballistic optical-depth
# limit.

const B2_MAG = 0.2e-3
param2 = prepare(; B = (r, t) -> SA[0.0, 0.0, B2_MAG], species = Proton)
T_g2 = get_gyroperiod(B2_MAG; species = Proton)

E0_2 = 2.0e3 * eV
v0_2 = sqrt(2 * E0_2 / Proton.m)
α0_2 = deg2rad(80.0)
u0_2 = SA[0.0, 0.0, 0.0, v0_2 * sin(α0_2), 0.0, v0_2 * cos(α0_2)]

n_O2 = 1.0e17
bg_O2 = TP.BackgroundNeutral(16.0 * Proton.m, n_O2, 300.0)

E_tab = [10.0, 100.0, 500.0, 1000.0, 2000.0, 5000.0, 1.0e4] .* eV
σ_cap_tab = [1.5e-20, 4.0e-20, 6.5e-20, 7.0e-20, 6.0e-20, 3.5e-20, 1.8e-20]
σ_str_tab = [0.0, 0.2e-20, 1.2e-20, 2.5e-20, 4.0e-20, 6.5e-20, 8.5e-20]
cs_cap = TP.TabulatedCrossSection(E_tab, σ_cap_tab)
cs_str = TP.TabulatedCrossSection(E_tab, σ_str_tab)
cs_el2 = TP.ConstantCrossSection(1.0e-20)

ν_max_2 = n_O2 * (maximum(σ_cap_tab) + maximum(σ_str_tab) + 1.0e-20) * (v0_2 + 2.0e4)
mcc_Hp = TP.MCCCollision(
    bg_O2,
    TP.ElectronCaptureCollision(
        cs_cap, 0.0; new_state = 0, scattering = TP.ForwardScattering(),
    ),
    TP.ElasticCollision(cs_el2; scattering = TP.ScreenedRutherfordScattering(0.02));
    ν_max = ν_max_2,
)
mcc_H0 = TP.MCCCollision(
    bg_O2,
    TP.ElectronStrippingCollision(
        cs_str, 13.6 * eV; new_state = 1, scattering = TP.ForwardScattering(),
    ),
    TP.ElasticCollision(cs_el2; scattering = TP.ScreenedRutherfordScattering(0.02));
    ν_max = ν_max_2,
)
csc2 = TP.ChargeStateCollision(Int8(1) => mcc_Hp, Int8(0) => mcc_H0)

od2 = OpticalDepthBoris(
    Boris(); safety = 0.01, max_optical_depth = 0.12, dt_max = 1.0 * T_g2,
)
rec2 = TP.CollisionEventRecorder(Float64)
prob2 = TraceProblem(u0_2, (0.0, 5.0 * T_g2), param2)
sol2 = solve(prob2, od2; collisions = csc2, seed = 19, recorder = rec2);

# To verify the charge-state transition statistics quantitatively, we also trace an
# ensemble of ``N = 2000`` monoenergetic particles with constant capture and stripping
# cross sections (``\sigma_{\mathrm{cap}} = 6\times 10^{-20}\,\mathrm{m}^2``,
# ``\sigma_{\mathrm{str}} = 4\times 10^{-20}\,\mathrm{m}^2``) via
# [`trace_boris_collisional!`](@ref TestParticle.trace_boris_collisional!) and compare the
# simulated neutral fraction ``f_{\mathrm{H}^0}(t)`` against the analytical two-state
# solution:
#
# ```math
# f_{\mathrm{H}^0}(t) =
# \frac{\sigma_{\mathrm{cap}}}{\sigma_{\mathrm{cap}} + \sigma_{\mathrm{str}}}
# \left(1 - e^{-(\nu_{\mathrm{cap}} + \nu_{\mathrm{str}}) t}\right).
# ```

σ_c_eq = 6.0e-20
σ_s_eq = 4.0e-20
mcc_Hp_eq = TP.MCCCollision(
    bg_O2,
    TP.ElectronCaptureCollision(
        TP.ConstantCrossSection(σ_c_eq), 0.0;
        new_state = 0, scattering = TP.ForwardScattering(),
    );
    ν_max = 2 * n_O2 * σ_c_eq * (v0_2 + 2.0e4),
)
mcc_H0_eq = TP.MCCCollision(
    bg_O2,
    TP.ElectronStrippingCollision(
        TP.ConstantCrossSection(σ_s_eq), 1.0e-30;
        new_state = 1, scattering = TP.ForwardScattering(),
    );
    ν_max = 2 * n_O2 * σ_s_eq * (v0_2 + 2.0e4),
)
csc_eq = TP.ChargeStateCollision(Int8(1) => mcc_Hp_eq, Int8(0) => mcc_H0_eq)

ν_c_eq = n_O2 * σ_c_eq * v0_2
ν_s_eq = n_O2 * σ_s_eq * v0_2
N_eq = 2000
xv_cur = zeros(Float64, N_eq, 6)
xv_cur[:, 4] .= v0_2
xv_nxt = similar(xv_cur)
st_cur = ones(Int8, N_eq)
st_nxt = similar(st_cur)

ts_eq = collect(range(0.0, 4.0 / (ν_c_eq + ν_s_eq); length = 17))
dt_eq = ts_eq[2] - ts_eq[1]
f_H0_sim = Float64[0.0]
od_eq = OpticalDepthBoris(Boris(); safety = 0.05, max_optical_depth = 0.1)
for k in 1:(length(ts_eq) - 1)
    TP.trace_boris_collisional!(
        xv_nxt, xv_cur, param2, dt_eq, ts_eq[k], 1, csc_eq, od_eq;
        states_in = st_cur, states_out = st_nxt, seed = 100 + k,
    )
    push!(f_H0_sim, mean(==(Int8(0)), st_nxt))
    xv_cur .= xv_nxt
    st_cur .= st_nxt
end

f_H0_ana(t) = (σ_c_eq / (σ_c_eq + σ_s_eq)) * (1 - exp(-(ν_c_eq + ν_s_eq) * t))

# Reconstruct per-step charge states along `sol2` from `rec2.events` to color the
# trajectory segments as ``\mathrm{H}^+`` vs ``\mathrm{H}^0``.

function segment_charge_states(
        ts::AbstractVector, events::AbstractVector{<:TP.CollisionEvent},
    )
    n_seg = length(ts) - 1
    seg_state = Vector{Int8}(undef, n_seg)
    state = Int8(1)
    ev_idx = 1
    n_ev = length(events)
    for i in 1:n_seg
        t_mid = 0.5 * (ts[i] + ts[i + 1])
        while ev_idx <= n_ev && events[ev_idx].t < t_mid
            state = events[ev_idx].state_after
            ev_idx += 1
        end
        seg_state[i] = state
    end
    return seg_state
end

seg_states = segment_charge_states(sol2.t, rec2.events)
xs2 = [u[1] for u in sol2.u]
ys2 = [u[2] for u in sol2.u]
dts2 = diff(sol2.t)
t2_step = sol2.t[1:(end - 1)] ./ T_g2

dt_gyro_ref = od2.safety * T_g2 * 1.0e6
dt_coll_ref = (od2.max_optical_depth / (n_O2 * 5.0e-20 * v0_2)) * 1.0e6

x2_min, x2_max = extrema(xs2)
y2_min, y2_max = extrema(ys2)
dx2 = x2_max - x2_min
dy2 = y2_max - y2_min

#!fold Plotting code
f2 = Figure(; size = (1040, 520), fontsize = 16)
ax2_xy = Axis(
    f2[1:2, 1];
    title = "(a) H⁺ ↔ H⁰ trajectory in uniform B",
    xlabel = "x [m]",
    ylabel = "y [m]",
    aspect = DataAspect(),
    limits = (
        (x2_min - 0.1 * dx2, x2_max + 0.1 * dx2),
        (y2_min - 0.1 * dy2, y2_max + 0.28 * dy2),
    ),
)

for (st_val, col, lbl) in (
        (Int8(1), wc[1], "H⁺ (gyro-arc)"),
        (Int8(0), wc[2], "H⁰ (ballistic)"),
    )
    px = Float64[]
    py = Float64[]
    for i in eachindex(seg_states)
        seg_states[i] == st_val || continue
        push!(px, xs2[i], xs2[i + 1], NaN)
        push!(py, ys2[i], ys2[i + 1], NaN)
    end
    lines!(ax2_xy, px, py; color = col, linewidth = 2.0, label = lbl)
end

cap_evs = filter(e -> e.kind == TP.REACTION_CAPTURE, rec2.events)
str_evs = filter(e -> e.kind == TP.REACTION_STRIPPING, rec2.events)
scatter!(
    ax2_xy, [e.r[1] for e in cap_evs], [e.r[2] for e in cap_evs];
    color = wc[6], marker = :dtriangle, markersize = 12, label = "Capture (H⁺ → H⁰)",
)
scatter!(
    ax2_xy, [e.r[1] for e in str_evs], [e.r[2] for e in str_evs];
    color = wc[3],
    marker = :utriangle,
    markersize = 12,
    label = "Stripping (H⁰ → H⁺)",
)
axislegend(
    ax2_xy; position = :lt, nbanks = 2, backgroundcolor = (:white, 0.9), labelsize = 13,
)

ax2_dt = Axis(
    f2[1, 2];
    title = "(b) OpticalDepthBoris adaptive step Δt",
    xlabel = L"t / T_g",
    ylabel = "Δt [μs]",
    yscale = log10,
    yticks = ([2, 5, 10, 20, 40], ["2", "5", "10", "20", "40"]),
    limits = (nothing, (1.5, 110.0)),
)
## Exclude the final remainder step to tspan[2] when showing steady adaptive step sizes.
n_show = length(dts2) - 1
stairs!(
    ax2_dt, t2_step[1:n_show], dts2[1:n_show] .* 1.0e6;
    step = :post, color = :black, linewidth = 1.6,
)
hlines!(
    ax2_dt, [dt_gyro_ref];
    color = wc[1], linestyle = :dash, linewidth = 1.5,
    label = L"\mathrm{H}^+\text{ gyro limit}",
)
hlines!(
    ax2_dt, [dt_coll_ref];
    color = wc[2], linestyle = :dot, linewidth = 1.8,
    label = L"\mathrm{H}^0\text{ optical-depth limit}",
)
axislegend(
    ax2_dt; position = :rt, nbanks = 2, backgroundcolor = (:white, 0.9), labelsize = 13,
)

ax2_eq = Axis(
    f2[2, 2];
    title = "(c) Two-state charge-fraction relaxation",
    xlabel = L"(\nu_{\mathrm{cap}} + \nu_{\mathrm{str}}) t",
    ylabel = L"\mathrm{H}^0\text{ fraction}",
)
τ_eq = ts_eq .* (ν_c_eq + ν_s_eq)
τ_fine = range(0.0, τ_eq[end]; length = 200)
lines!(
    ax2_eq, τ_fine, f_H0_ana.(τ_fine ./ (ν_c_eq + ν_s_eq));
    color = :black, linewidth = 2.0, label = "Analytical",
)
scatter!(
    ax2_eq, τ_eq, f_H0_sim;
    color = wc[1], markersize = 9, label = "Ensemble (N = $N_eq)",
)
hlines!(
    ax2_eq, [σ_c_eq / (σ_c_eq + σ_s_eq)];
    color = :gray50, linestyle = :dash, linewidth = 1.4,
    label = "Equilibrium (0.60)",
)
axislegend(ax2_eq; position = :rb, backgroundcolor = (:white, 0.9), labelsize = 13)
colsize!(f2.layout, 1, Relative(0.46))

f2 = DisplayAs.PNG(f2) #hide
#!endfold

# In panel (b), `OpticalDepthBoris` takes ``\sim 12\times`` larger ballistic time steps
# during neutral `H⁰` flights (`~39 μs`) than during magnetized `H⁺` gyration
# (`~3.3 μs`), while panel (c) shows the ensemble neutral fraction relaxing cleanly to the
# analytical equilibrium
# ``\sigma_{\mathrm{cap}} / (\sigma_{\mathrm{cap}} + \sigma_{\mathrm{str}}) = 0.60``.

# ## Stage 3: Stratified Planetary Neutral-Shell Ensemble
#
# Finally, we model ``1\,\mathrm{keV}`` solar-wind protons precipitating downward into a
# Mars-like spherical neutral shell spanning altitudes ``80\text{–}350\,\mathrm{km}``
# (`R_P = 3390 km`, [`AbsorbingShell`](@ref TestParticle.AbsorbingShell)) permeated by a
# uniform draped horizontal magnetic field ``B_y = 40\,\mathrm{nT}``.
#
# A collisionless ``1\,\mathrm{keV}`` proton has gyroradius
# ``r_L \approx 114\,\mathrm{km}``, so launching vertically downward from
# ``350\,\mathrm{km}`` reflects it magnetically near
# ``h_{\mathrm{turn}} \approx 236\,\mathrm{km}`` back out the outer boundary. Here we build
# the stratified two-species thermosphere (``\mathrm{CO}_2`` and ``\mathrm{O}``) with
# [Exosphere.jl](https://github.com/JuliaSpacePhysics/Exosphere.jl) (`NeutralSpecies`,
# `NeutralPopulation`, `ExponentialProfile`, `ConstantTemperature`, `OpticalDepth`, and
# `ExosphereModel`), wrap it directly into
# [`NeutralAtmosphere`](@ref TestParticle.NeutralAtmosphere) via `TestParticleExosphereExt`,
# and compose the neutral ``\mathrm{H}^0`` branch with Chapman-attenuated solar EUV
# [`PhotoionizationTransition`](@ref TestParticle.PhotoionizationTransition) via
# [`CompositeCollision`](@ref TestParticle.CompositeCollision). Charge-exchange/capture
# converts ions into unmagnetized ``\mathrm{H}^0`` atoms that bypass the magnetic barrier
# and deposit energy deep in the lower thermosphere before thermalizing (`E_min = 20 eV`) or
# escaping.

const R_P = 3390.0e3
const R_IN = R_P + 80.0e3
const R_OUT = R_P + 350.0e3
const B_DRAPED = 40.0e-9

B_mars(r, t) = SA[0.0, B_DRAPED, 0.0]
param3 = prepare(; B = B_mars, species = Proton)

pop_CO2 = NeutralPopulation(
    NeutralSpecies("CO2"),
    ExponentialProfile(2.0e18, R_IN, 15.0e3);
    temperature = ConstantTemperature(200.0),
)
pop_O = NeutralPopulation(
    NeutralSpecies("O"),
    ExponentialProfile(3.0e16, R_IN, 35.0e3);
    temperature = ConstantTemperature(200.0),
)
exo_mars = ExosphereModel(
    pop_CO2, pop_O;
    planet_radius = R_IN,
    optical_depth = OpticalDepth(
        ;
        cross_sections = (2.5e-21, 1.0e-21),
        solar_dir = (0.0, 0.0, 1.0),
        chapman = true,
    ),
)

cs_el_Hp = TP.ConstantCrossSection(3.0e-20)
cs_ex_Hp = TP.ConstantCrossSection(2.0e-20)
cs_iz_Hp = TP.ConstantCrossSection(3.5e-20)
cs_cap3 = TP.ConstantCrossSection(4.0e-20)

cs_el_H0 = TP.ConstantCrossSection(2.5e-20)
cs_ex_H0 = TP.ConstantCrossSection(1.5e-20)
cs_iz_H0 = TP.ConstantCrossSection(3.0e-20)
cs_str3 = TP.ConstantCrossSection(3.5e-20)

atm_Hp = TP.NeutralAtmosphere(
    exo_mars,
    (
        TP.ElasticCollision(cs_el_Hp; scattering = TP.ScreenedRutherfordScattering(0.02)),
        TP.ExcitationCollision(cs_ex_Hp, 5.0 * eV; scattering = TP.ForwardScattering()),
        TP.IonizationCollision(
            cs_iz_Hp, 13.8 * eV;
            secondary = TP.OpalSecondaryEnergy(12.0 * eV),
            scattering = TP.ForwardScattering(),
        ),
        TP.ElectronCaptureCollision(
            cs_cap3, 0.0; new_state = 0, scattering = TP.ForwardScattering(),
        ),
    ),
    (
        TP.ElasticCollision(cs_el_Hp; scattering = TP.ScreenedRutherfordScattering(0.02)),
        TP.IonizationCollision(
            cs_iz_Hp, 13.6 * eV;
            secondary = TP.OpalSecondaryEnergy(12.0 * eV),
            scattering = TP.ForwardScattering(),
        ),
        TP.ElectronCaptureCollision(
            cs_cap3, 0.0; new_state = 0, scattering = TP.ForwardScattering(),
        ),
    ),
)

atm_H0 = TP.NeutralAtmosphere(
    exo_mars,
    (
        TP.ElasticCollision(cs_el_H0; scattering = TP.ScreenedRutherfordScattering(0.02)),
        TP.ExcitationCollision(cs_ex_H0, 5.0 * eV; scattering = TP.ForwardScattering()),
        TP.IonizationCollision(
            cs_iz_H0, 13.8 * eV;
            secondary = TP.OpalSecondaryEnergy(12.0 * eV),
            scattering = TP.ForwardScattering(),
        ),
        TP.ElectronStrippingCollision(
            cs_str3, 13.6 * eV; new_state = 1, scattering = TP.ForwardScattering(),
        ),
    ),
    (
        TP.ElasticCollision(cs_el_H0; scattering = TP.ScreenedRutherfordScattering(0.02)),
        TP.IonizationCollision(
            cs_iz_H0, 13.6 * eV;
            secondary = TP.OpalSecondaryEnergy(12.0 * eV),
            scattering = TP.ForwardScattering(),
        ),
        TP.ElectronStrippingCollision(
            cs_str3, 13.6 * eV; new_state = 1, scattering = TP.ForwardScattering(),
        ),
    ),
)

photo_H0 = TP.PhotoionizationTransition(3.2e-8, exo_mars)
csc3 = TP.ChargeStateCollision(
    Int8(1) => atm_Hp, Int8(0) => TP.CompositeCollision(atm_H0, photo_H0),
)
shell = TP.AbsorbingShell(R_IN, R_OUT)

N3 = 2000
E0_3 = 1.0e3 * eV
v0_3 = sqrt(2 * E0_3 / Proton.m)
rL_3 = get_gyroradius(SA[0.0, 0.0, -v0_3], SA[0.0, B_DRAPED, 0.0]; species = Proton)
h_turn_km = (R_OUT - 1.0e3 - rL_3 - R_P) / 1.0e3

xv_in = zeros(Float64, N3, 6)
xv_in[:, 3] .= R_OUT - 1.0e3
xv_in[:, 6] .= -v0_3

xv_out = similar(xv_in)
fates_coll = fill(TP.FATE_ACTIVE, N3)
hist = TP.RadialDepositionHistogram(54, R_IN, R_OUT)
od3 = OpticalDepthBoris(
    Boris(); safety = 0.05, max_optical_depth = 0.15, dt_max = 0.1, max_substeps = 1024,
)

TP.trace_boris_collisional!(
    xv_out, xv_in, param3, 0.01, 0.0, 1000, csc3, od3;
    boundary = shell, E_min = 20.0 * eV, seed = 2026, fates = fates_coll, recorder = hist,
)

xv_out_nc = similar(xv_in)
fates_nocol = fill(TP.FATE_ACTIVE, N3)
TP.trace_boris_collisional!(
    xv_out_nc, xv_in, param3, 0.01, 0.0, 1000, TP.NoCollision(), od3;
    boundary = shell, fates = fates_nocol,
);

# Let's summarize the Stage 3 deposition peak and exit-fate statistics:

alt_km = (TP.radial_centers(hist) .- R_P) ./ 1.0e3
dr_km = inv(hist.inv_dr) / 1.0e3
dE_per_p_km = hist.energy_loss ./ (eV * N3 * dr_km)
Esec_per_p_km = hist.secondary_energy ./ (eV * N3 * dr_km)

#!fold Helper utilities
function summarize_stage3(hist, fates_coll, fates_nocol, alt_km, E0_eV, N)
    imax = argmax(hist.energy_loss)
    dep_frac = 100.0 * sum(hist.energy_loss) / (N * E0_eV * eV)
    io = IOBuffer()
    println(io, "| Metric | Collisional | Collisionless |")
    println(io, "| :--- | ---: | ---: |")
    @printf(io, "| Deposited energy fraction | %.1f%% | 0.0%% |\n", dep_frac)
    @printf(io, "| Peak deposition altitude | %.1f km | — |\n", alt_km[imax])
    for (f, lbl) in (
            (TP.FATE_THERMALIZED, "Thermalized (E ≤ 20 eV)"),
            (TP.FATE_OUTER_BOUNDARY, "Escaped / backscattered (outer)"),
            (TP.FATE_INNER_BOUNDARY, "Absorbed at lower boundary"),
            (TP.FATE_ACTIVE, "Still active at t_end"),
            (TP.FATE_MAX_SUBSTEPS, "Max substeps exceeded"),
        )
        pc = 100.0 * count(==(f), fates_coll) / N
        pn = 100.0 * count(==(f), fates_nocol) / N
        @printf(io, "| %s | %.2f%% | %.2f%% |\n", lbl, pc, pn)
    end
    return Markdown.parse(String(take!(io)))
end
#!endfold

summarize_stage3(hist, fates_coll, fates_nocol, alt_km, 1000.0, N3) #hide

# Now we plot the altitude profiles of energy deposition, reaction rates, and exit fates.

#!fold Plotting code
f3 = Figure(; size = (1140, 440), fontsize = 16)

ax3_E = Axis(
    f3[1, 1];
    title = "(a) Energy deposition profile",
    xlabel = "Energy per proton [eV / km]",
    ylabel = "Altitude [km]",
    limits = (nothing, (80, 350)),
)
lines!(
    ax3_E, dE_per_p_km, alt_km;
    color = wc[1], linewidth = 2.2, label = "Projectile ΔE",
)
lines!(
    ax3_E, Esec_per_p_km, alt_km;
    color = wc[2], linewidth = 2.0, linestyle = :dash, label = "Secondary e⁻",
)
hlines!(
    ax3_E, [h_turn_km];
    color = :gray35, linestyle = :dot, linewidth = 1.6,
    label = "No-coll turning alt.",
)
axislegend(ax3_E; position = :rt, backgroundcolor = (:white, 0.9), labelsize = 13)

ax3_R = Axis(
    f3[1, 2];
    title = "(b) Reaction profiles",
    xlabel = "Events per proton [km⁻¹]",
    yticklabelsvisible = false,
    limits = (nothing, (80, 350)),
)
for (arr, lbl, col, ls) in (
        (hist.ionization_counts, "Ionization", wc[3], :solid),
        (hist.capture_counts, "Capture (H⁺ → H⁰)", wc[6], :dash),
        (hist.stripping_counts, "Stripping (H⁰ → H⁺)", wc[5], :dashdot),
        (hist.excitation_counts, "Excitation", wc[4], :dot),
    )
    lines!(
        ax3_R, arr ./ (N3 * dr_km), alt_km;
        color = col, linewidth = 2.0, linestyle = ls, label = lbl,
    )
end
axislegend(ax3_R; position = :rt, backgroundcolor = (:white, 0.9), labelsize = 13)
linkyaxes!(ax3_E, ax3_R)

ax3_F = Axis(
    f3[1, 3];
    title = "(c) Exit fate breakdown",
    xticks = (1:4, ["Thermal.", "Escaped", "Inner", "Active"]),
    ylabel = "Fraction [%]",
    limits = (nothing, (0, 108)),
)
fate_cats = (
    TP.FATE_THERMALIZED,
    TP.FATE_OUTER_BOUNDARY,
    TP.FATE_INNER_BOUNDARY,
    TP.FATE_ACTIVE,
)
pct_coll = [100.0 * count(==(f), fates_coll) / N3 for f in fate_cats]
pct_nocol = [100.0 * count(==(f), fates_nocol) / N3 for f in fate_cats]
xs_bar = repeat(1:4; outer = 2)
ys_bar = vcat(pct_coll, pct_nocol)
grp_bar = vcat(fill(1, 4), fill(2, 4))
barplot!(
    ax3_F, xs_bar, ys_bar;
    dodge = grp_bar,
    color = [g == 1 ? wc[1] : wc[7] for g in grp_bar],
)
poly!(ax3_F, Point2f[(NaN, NaN)]; color = wc[1], label = "Collisional")
poly!(ax3_F, Point2f[(NaN, NaN)]; color = wc[7], label = "Collisionless")
axislegend(ax3_F; position = :rt, backgroundcolor = (:white, 0.9), labelsize = 13)

f3 = DisplayAs.PNG(f3) #hide
#!endfold

# Without collisions, ``100\%`` of incident protons reflect above
# ``h_{\mathrm{turn}} \approx 235\,\mathrm{km}`` and exit the outer boundary. Charge-state
# cycling allows neutralized ``\mathrm{H}^0`` atoms to penetrate below the magnetic barrier,
# producing a sharp thermospheric Bragg-like energy deposition and ionization peak around
# ``160\,\mathrm{km}`` and thermalizing roughly a third of the incident flux while the rest
# escapes upward after backscattering or stripping.
