module PolarizationDriftDemo

using LinearAlgebra: norm
using StaticArrays: SVector, SA
using TestParticle
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "polarization_drift",
    "Interactive Polarization Drift (WasmGC + WasmMakie)",
    "render_polarization_drift",
    940,
    540,
    CameraSpec(230.0, 22.5, 100.0),
    ControlSpec[
        slider_spec("dedt_nv", "Ramp dE/dt", 0.02, 0.5, 0.02, 0.1; unit = "nV/(m·s)", decimals = 2),
        slider_spec("bz_nt", "Magnetic Field Bz", 5.0, 25.0, 0.5, 10.0; unit = "nT", decimals = 1),
        slider_spec("vy0", "Initial vy", 0.0, 2.0, 0.05, 1.0; unit = "m/s", decimals = 2),
        slider_spec("t_end", "Trace Time", 20.0, 120.0, 5.0, 100.0; unit = "s"),
    ],
    PresetSpec[],
)

struct LinearRampE
    rate::Float64
end

@inline (f::LinearRampE)(::AbstractVector, t::Float64) = SA[0.0, f.rate * t, 0.0]

struct ConstBField
    val::SVector{3, Float64}
end

@inline (f::ConstBField)(::AbstractVector) = f.val

struct PolarizationResult
    orb::WasmDemoCommon.BorisSamples
    ey_nv::Vector{Float64}
    xgc::Vector{Float64}
    ygc::Vector{Float64}
    zgc::Vector{Float64}
end

function _trace_polarization(
        dedt_nv::Float64,
        bz_nt::Float64,
        vy0::Float64,
        t_end::Float64,
    )::PolarizationResult
    rate = dedt_nv * 1.0e-9
    bz = bz_nt * 1.0e-9
    efield = dynamic_field(LinearRampE(rate))
    bfield = static_field(ConstBField(SA[0.0, 0.0, bz]))
    p = TestParticle.prepare(; E = efield, B = bfield, species = TestParticle.Proton)

    r0 = SA[1.0, 0.0, 0.0]
    v0 = SA[0.0, vy0, 0.1]
    t_gyro = 2.0 * Float64(pi) / (abs(p.q2m) * bz)
    dt_raw = min(0.05, t_gyro / 40.0)
    orb = boris_trace_samples(
        r0, v0, p, t_end, dt_raw; max_nt = Int64(10_000), max_pts = Int64(1000)
    )

    n = length(orb.ts)
    ey_nv = Vector{Float64}(undef, n)
    xgc = Vector{Float64}(undef, n)
    ygc = Vector{Float64}(undef, n)
    zgc = Vector{Float64}(undef, n)
    for i in 1:n
        t = orb.ts[i]
        ey_nv[i] = dedt_nv * t
        gc = TestParticle.get_gc(
            SA[orb.xs[i], orb.ys[i], orb.zs[i], orb.vxs[i], orb.vys[i], orb.vzs[i], t],
            p; use_vE = true,
        )
        xgc[i] = gc[1]
        ygc[i] = gc[2]
        zgc[i] = gc[3]
    end
    return PolarizationResult(orb, ey_nv, xgc, ygc, zgc)
end

function build_figure(
        dedt_nv::Float64,
        bz_nt::Float64,
        vy0::Float64,
        t_end::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::WasmMakie.Figure
    res = _trace_polarization(dedt_nv, bz_nt, vy0, t_end)
    orb = res.orb

    fig = WasmMakie.Figure(; size = (940.0, 540.0), fontsize = 12)
    gl_left = fig[1, 1] = WasmMakie.GridLayout()

    ax_pos = WasmMakie.Axis(
        gl_left[1, 1]; ylabel = "Position [m]", title = "Polarization Drift Case"
    )
    WasmMakie.lines!(ax_pos, orb.ts, orb.xs; linewidth = 1.4, label = "x")
    WasmMakie.lines!(ax_pos, orb.ts, orb.ys; linewidth = 1.4, label = "y")
    WasmMakie.lines!(ax_pos, orb.ts, orb.zs; linewidth = 1.4, label = "z")
    WasmMakie.axislegend(
        ax_pos; position = :lt, framevisible = true, backgroundcolor = (:white, 0.7)
    )
    WasmMakie.hidexdecorations!(ax_pos; grid = false)

    ax_f = WasmMakie.Axis(gl_left[2, 1]; ylabel = "Ey [nV/m]")
    WasmMakie.lines!(ax_f, orb.ts, res.ey_nv; color = :darkorange, linewidth = 1.6, label = "Ey")
    WasmMakie.axislegend(
        ax_f; position = :lt, framevisible = true, backgroundcolor = (:white, 0.7)
    )
    WasmMakie.hidexdecorations!(ax_f; grid = false)

    ax_vel = WasmMakie.Axis(gl_left[3, 1]; xlabel = "Time [s]", ylabel = "Velocity [m/s]")
    WasmMakie.lines!(ax_vel, orb.ts, orb.vxs; linewidth = 1.4, label = "vx")
    WasmMakie.lines!(ax_vel, orb.ts, orb.vys; linewidth = 1.4, label = "vy")
    WasmMakie.lines!(ax_vel, orb.ts, orb.vzs; linewidth = 1.4, label = "vz")
    WasmMakie.axislegend(
        ax_vel; position = :lt, framevisible = true, backgroundcolor = (:white, 0.7)
    )
    WasmMakie.linkxaxes!(ax_pos, ax_f, ax_vel)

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

function render_polarization_drift(
        dedt_nv::Float64,
        bz_nt::Float64,
        vy0::Float64,
        t_end::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::Nothing
    fig = build_figure(dedt_nv, bz_nt, vy0, t_end, az_deg, el_deg, zoom_pct)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    res = _trace_polarization(0.1, 10.0, 1.0, 100.0)
    @assert all(isfinite, res.xgc) && all(isfinite, res.orb.xs)
    @assert res.xgc[end] > res.xgc[1] && res.ygc[end] > res.ygc[1]

    fig = build_figure(0.1, 10.0, 1.0, 100.0, 230.0, 22.5, 100.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 50
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC,
        render_polarization_drift,
        ntuple(_ -> Float64, 7),
        verify_native,
        out_dir;
        source_files = [String(@__FILE__)],
        force,
    )
end

end # module
