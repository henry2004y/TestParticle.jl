module GravityDriftDemo

using StaticArrays: SVector, SA
using TestParticle
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "gravity_drift",
    "Interactive Gravity Drift (WasmGC + WasmMakie)",
    "render_gravity_drift",
    940,
    500,
    CameraSpec(230.0, 22.5, 100.0),
    ControlSpec[
        slider_spec("g_acc", "Gravity g", 2.0, 25.0, 0.5, 9.8; unit = "m/s²", decimals = 1),
        slider_spec("by_nt", "Magnetic Field By", 5.0, 30.0, 0.5, 10.0; unit = "nT", decimals = 1),
        slider_spec("vx0", "Initial vx", -2.0, 2.0, 0.1, 0.0; unit = "m/s", decimals = 1),
        slider_spec("t_end", "Trace Time", 0.5, 5.0, 0.25, 2.0; unit = "s", decimals = 2),
    ],
    PresetSpec[],
)

struct ConstVecForce
    val::SVector{3, Float64}
end

@inline (f::ConstVecForce)(::AbstractVector) = f.val

struct GravityResult
    orb::WasmDemoCommon.BorisSamples
    xgc::Vector{Float64}
    ygc::Vector{Float64}
    zgc::Vector{Float64}
end

function _trace_gravity(
        g_acc::Float64,
        by_nt::Float64,
        vx0::Float64,
        t_end::Float64,
    )::GravityResult
    by = by_nt * 1.0e-9
    bfield = static_field(ConstVecForce(SA[0.0, by, 0.0]))
    ffield = static_field(ConstVecForce(SA[0.0, 0.0, -TestParticle.Proton.m * g_acc]))
    p = TestParticle.prepare(; B = bfield, F = ffield, species = TestParticle.Proton)

    r0 = SA[1.0, 0.0, 0.0]
    v0 = SA[vx0, 0.0, 0.0]
    t_gyro = 2.0 * Float64(pi) / (abs(p.q2m) * by)
    dt_raw = min(0.02, t_gyro / 40.0)
    orb = boris_trace_samples(
        r0, v0, p, t_end, dt_raw; max_nt = Int64(5_000), max_pts = Int64(800)
    )

    n = length(orb.ts)
    xgc = Vector{Float64}(undef, n)
    ygc = Vector{Float64}(undef, n)
    zgc = Vector{Float64}(undef, n)
    for i in 1:n
        gc = TestParticle.get_gc(
            SA[orb.xs[i], orb.ys[i], orb.zs[i], orb.vxs[i], orb.vys[i], orb.vzs[i]],
            p,
        )
        xgc[i] = gc[1]
        ygc[i] = gc[2]
        zgc[i] = gc[3]
    end
    return GravityResult(orb, xgc, ygc, zgc)
end

function build_figure(
        g_acc::Float64,
        by_nt::Float64,
        vx0::Float64,
        t_end::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::WasmMakie.Figure
    res = _trace_gravity(g_acc, by_nt, vx0, t_end)
    orb = res.orb

    fig = WasmMakie.Figure(; size = (940.0, 500.0), fontsize = 12)
    gl_left = fig[1, 1] = WasmMakie.GridLayout()

    ax_pos = WasmMakie.Axis(
        gl_left[1, 1]; ylabel = "Position [m]", title = "Gravity Drift Case"
    )
    WasmMakie.lines!(ax_pos, orb.ts, orb.xs; linewidth = 1.4, label = "x")
    WasmMakie.lines!(ax_pos, orb.ts, orb.ys; linewidth = 1.4, label = "y")
    WasmMakie.lines!(ax_pos, orb.ts, orb.zs; linewidth = 1.4, label = "z")
    WasmMakie.axislegend(
        ax_pos; position = :lt, framevisible = true, backgroundcolor = (:white, 0.7)
    )
    WasmMakie.hidexdecorations!(ax_pos; grid = false)

    ax_vel = WasmMakie.Axis(gl_left[2, 1]; xlabel = "Time [s]", ylabel = "Velocity [m/s]")
    WasmMakie.lines!(ax_vel, orb.ts, orb.vxs; linewidth = 1.4, label = "vx")
    WasmMakie.lines!(ax_vel, orb.ts, orb.vys; linewidth = 1.4, label = "vy")
    WasmMakie.lines!(ax_vel, orb.ts, orb.vzs; linewidth = 1.4, label = "vz")
    WasmMakie.axislegend(
        ax_vel; position = :lt, framevisible = true, backgroundcolor = (:white, 0.7)
    )
    WasmMakie.linkxaxes!(ax_pos, ax_vel)

    ax3 = WasmMakie.Axis3(
        fig[1, 2];
        title = "3D Trajectory",
        xlabel = "x [m]",
        ylabel = "y [m]",
        zlabel = "z [m]",
        aspect = :data,
        azimuth = az_deg * (Float64(pi) / 180.0),
        elevation = el_deg * (Float64(pi) / 180.0),
        zoom_mult = zoom_pct / 100.0,
        perspectiveness = 0.2,
    )
    WasmMakie.lines!(
        ax3, orb.xs, orb.ys, orb.zs; color = (:black, 0.5), linewidth = 1.2, label = "Particle"
    )
    WasmMakie.lines!(
        ax3, res.xgc, res.ygc, res.zgc; color = :red, linewidth = 2.2, label = "GC from Orbit"
    )
    return fig
end

function render_gravity_drift(
        g_acc::Float64,
        by_nt::Float64,
        vx0::Float64,
        t_end::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::Nothing
    fig = build_figure(g_acc, by_nt, vx0, t_end, az_deg, el_deg, zoom_pct)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    res = _trace_gravity(9.8, 10.0, 0.0, 2.0)
    @assert all(isfinite, res.xgc) && all(isfinite, res.orb.xs)
    q2m = TestParticle.Proton.q / TestParticle.Proton.m
    v_g = 9.8 / (q2m * 10.0e-9)
    @assert isapprox(res.xgc[end], res.xgc[1] + v_g * 2.0; rtol = 0.05)

    fig = build_figure(9.8, 10.0, 0.0, 2.0, 230.0, 22.5, 100.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 50
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC,
        render_gravity_drift,
        ntuple(_ -> Float64, 7),
        verify_native,
        out_dir;
        source_files = [String(@__FILE__)],
        force,
    )
end

end # module
