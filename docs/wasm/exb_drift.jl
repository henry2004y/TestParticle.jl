module ExBDriftDemo

using LinearAlgebra: norm, ⋅, ×
using StaticArrays: SVector, SA
using TestParticle
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "exb_drift",
    "Interactive ExB Drift (WasmGC + WasmMakie)",
    "render_exb_drift",
    960,
    480,
    CameraSpec(230.0, 22.5, 100.0),
    ControlSpec[
        slider_spec("ex", "Electric Field Ex", 0.0, 8.0, 0.1, 0.1; unit = "nV/m", decimals = 1),
        slider_spec("bz", "Magnetic Field Bz", 5.0, 25.0, 0.5, 10.0; unit = "nT", decimals = 1),
        slider_spec("vy0", "Initial vy", 0.0, 2.0, 0.05, 1.0; unit = "m/s", decimals = 2),
        slider_spec("tend", "Trace Time", 10.0, 60.0, 2.0, 40.0; unit = "s"),
    ],
    PresetSpec[
        PresetSpec(
            "small",
            "Small Drift (Loops)",
            ["ex" => 0.1, "bz" => 10.0, "vy0" => 1.0, "tend" => 40.0],
        ),
        PresetSpec(
            "large",
            "Large Drift (Cycloid)",
            ["ex" => 5.0, "bz" => 10.0, "vy0" => 0.0, "tend" => 40.0],
        ),
    ],
)

struct ExBResult
    orb::WasmDemoCommon.BorisSamples
    xgc::Vector{Float64}
    ygc::Vector{Float64}
    zgc::Vector{Float64}
    energy_ev::Vector{Float64}
end

function _trace_exb(
        ex_nv::Float64,
        bz_nt::Float64,
        vy0::Float64,
        t_end::Float64,
    )::ExBResult
    e0 = SA[ex_nv * 1.0e-9, 0.0, 0.0]
    b0 = SA[0.0, 0.0, bz_nt * 1.0e-9]
    efield = static_field(_ -> e0)
    bfield = static_field(_ -> b0)
    p = TestParticle.prepare(; E = efield, B = bfield, species = TestParticle.Proton)

    r0 = SA[1.0, 0.0, 0.0]
    v0 = SA[0.0, vy0, 0.1]
    u0 = SA[r0[1], r0[2], r0[3], v0[1], v0[2], v0[3]]

    b_mag = norm(b0)
    t_gyro = 2.0 * Float64(pi) / (abs(p.q2m) * b_mag)
    dt_raw = min(0.02, t_gyro / 40.0)
    orb = boris_trace_samples(r0, v0, p, t_end, dt_raw; max_nt = Int64(12_000), max_pts = Int64(900))

    xgc0 = TestParticle.get_gc(u0, p)
    bhat = b0 / b_mag
    v_gc = (e0 × b0) / (b_mag * b_mag) + (v0 ⋅ bhat) * bhat

    n = length(orb.ts)
    xgc = Vector{Float64}(undef, n)
    ygc = Vector{Float64}(undef, n)
    zgc = Vector{Float64}(undef, n)
    energy_ev = Vector{Float64}(undef, n)
    inv_2q2m = 0.5 / p.q2m

    for i in 1:n
        t = orb.ts[i]
        xgc[i] = xgc0[1] + v_gc[1] * t
        ygc[i] = xgc0[2] + v_gc[2] * t
        zgc[i] = xgc0[3] + v_gc[3] * t
        v2 = orb.vxs[i]^2 + orb.vys[i]^2 + orb.vzs[i]^2
        energy_ev[i] = inv_2q2m * v2
    end

    return ExBResult(orb, xgc, ygc, zgc, energy_ev)
end

function build_figure(
        ex_nv::Float64,
        bz_nt::Float64,
        vy0::Float64,
        t_end::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::WasmMakie.Figure
    res = _trace_exb(ex_nv, bz_nt, vy0, t_end)
    orb = res.orb
    xgc = res.xgc
    ygc = res.ygc
    zgc = res.zgc
    energy_ev = res.energy_ev

    fig = WasmMakie.Figure(; size = (960.0, 480.0), fontsize = 12)

    gl_left = fig[1, 1] = WasmMakie.GridLayout()
    ax_pos = WasmMakie.Axis(
        gl_left[1, 1];
        ylabel = "Position [m]",
        title = "ExB Drift Trajectory",
    )
    WasmMakie.lines!(ax_pos, orb.ts, orb.xs; linewidth = 1.5, label = "x")
    WasmMakie.lines!(ax_pos, orb.ts, orb.ys; linewidth = 1.5, label = "y")
    WasmMakie.lines!(ax_pos, orb.ts, orb.zs; linewidth = 1.5, label = "z")
    WasmMakie.axislegend(
        ax_pos; position = :lt, framevisible = true, backgroundcolor = (:white, 0.7)
    )
    WasmMakie.hidexdecorations!(ax_pos; grid = false)

    ax_vel = WasmMakie.Axis(gl_left[2, 1]; xlabel = "Time [s]", ylabel = "Velocity [m/s]")
    WasmMakie.lines!(ax_vel, orb.ts, orb.vxs; linewidth = 1.5, label = "vx")
    WasmMakie.lines!(ax_vel, orb.ts, orb.vys; linewidth = 1.5, label = "vy")
    WasmMakie.lines!(ax_vel, orb.ts, orb.vzs; linewidth = 1.5, label = "vz")
    WasmMakie.axislegend(
        ax_vel; position = :lt, framevisible = true, backgroundcolor = (:white, 0.7)
    )
    WasmMakie.linkxaxes!(ax_pos, ax_vel)

    ax_3d = WasmMakie.Axis3(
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
        ax_3d, orb.xs, orb.ys, orb.zs; color = (:black, 0.55), linewidth = 1.2
    )
    WasmMakie.lines!(ax_3d, xgc, ygc, zgc; color = :red, linewidth = 2.5)

    gl_right = fig[1, 3] = WasmMakie.GridLayout()
    ax_2d = WasmMakie.Axis(
        gl_right[1, 1];
        title = "Y-X Plane Trajectory",
        xlabel = "y [m]",
        ylabel = "x [m]",
        aspect = WasmMakie.DataAspect(),
    )
    WasmMakie.lines!(
        ax_2d, orb.ys, orb.xs; color = (:black, 0.5), linewidth = 1.2, label = "Particle"
    )
    WasmMakie.lines!(ax_2d, ygc, xgc; color = :red, linewidth = 2.0, label = "GC")

    n = length(orb.ts)
    n_sc = min(n, Int64(180))
    ys_sc = Vector{Float64}(undef, n_sc)
    xs_sc = Vector{Float64}(undef, n_sc)
    es_sc = Vector{Float64}(undef, n_sc)
    for k in 1:n_sc
        idx = k == n_sc ? n : (1 + fld((k - 1) * (n - 1), max(1, n_sc - 1)))
        ys_sc[k] = orb.ys[idx]
        xs_sc[k] = orb.xs[idx]
        es_sc[k] = energy_ev[idx]
    end
    sc = WasmMakie.scatter!(
        ax_2d, ys_sc, xs_sc; color = es_sc, colormap = :Spectral, markersize = 5.5
    )
    WasmMakie.Colorbar(gl_right[1, 2], sc; label = "Energy [eV]")
    WasmMakie.axislegend(
        ax_2d; position = :rt, framevisible = true, backgroundcolor = (:white, 0.7)
    )

    return fig
end

function render_exb_drift(
        ex_nv::Float64,
        bz_nt::Float64,
        vy0::Float64,
        t_end::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::Nothing
    fig = build_figure(ex_nv, bz_nt, vy0, t_end, az_deg, el_deg, zoom_pct)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    for (ex_nv, bz_nt, vy0, t_end) in ((0.1, 10.0, 1.0, 40.0), (5.0, 10.0, 0.0, 40.0))
        res = _trace_exb(ex_nv, bz_nt, vy0, t_end)
        vd_y = -(ex_nv * 1.0e-9) / (bz_nt * 1.0e-9)
        @assert isapprox(res.ygc[end], res.ygc[1] + vd_y * t_end; atol = 1.0e-6)
        @assert all(isfinite, res.energy_ev)
        fig = build_figure(ex_nv, bz_nt, vy0, t_end, 230.0, 22.5, 100.0)
        rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
        WasmMakie.render!(fig, rec)
        @assert length(rec.commands) > 50
    end
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC,
        render_exb_drift,
        ntuple(_ -> Float64, 7),
        verify_native,
        out_dir;
        source_files = [String(@__FILE__)],
        force,
    )
end

end # module
