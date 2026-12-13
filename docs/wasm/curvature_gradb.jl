module CurvatureGradBDemo

using LinearAlgebra: norm
using StaticArrays: SVector, SA
using TestParticle
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "curvature_gradb",
    "Interactive Curvature & Grad-B Drifts (WasmGC + WasmMakie)",
    "render_curvature_gradb",
    920,
    480,
    CameraSpec(230.0, 22.5, 100.0),
    ControlSpec[
        toggle_spec("mode", "Grad-B + E Mode (off = Curvature B)", false),
        slider_spec("b0", "Reference Field B0", 5.0, 25.0, 0.5, 10.0; unit = "nT", decimals = 1),
        slider_spec("grad_rel", "Grad-B Ratio g", 0.02, 0.3, 0.01, 0.1; decimals = 2),
        slider_spec("vy0", "Initial vy", 0.2, 2.0, 0.05, 1.0; unit = "m/s", decimals = 2),
        slider_spec("tend", "Trace Time", 10.0, 60.0, 2.0, 40.0; unit = "s"),
        toggle_spec("show_part", "Particle (Boris)", true; group = "curves"),
        toggle_spec("show_ogc", "GC from Orbit", true; group = "curves"),
        toggle_spec("show_agc", "Analytic GC (RK4)", true; group = "curves"),
    ],
    PresetSpec[
        PresetSpec(
            "curvature",
            "Curvature B",
            ["mode" => 0.0, "b0" => 10.0, "grad_rel" => 0.1, "vy0" => 1.0, "tend" => 40.0],
        ),
        PresetSpec(
            "gradb",
            "Grad-B + E",
            ["mode" => 1.0, "b0" => 10.0, "grad_rel" => 0.1, "vy0" => 1.0, "tend" => 20.0],
        ),
    ],
)

struct CurvedBField
    b0_tesla::Float64
end

@inline function (f::CurvedBField)(r::AbstractVector)
    rho2 = max(muladd(r[1], r[1], r[2] * r[2]), 1.0e-12)
    scale = f.b0_tesla / rho2
    return SA[r[2] * scale, -r[1] * scale, zero(scale)]
end

struct GradBField
    b0_tesla::Float64
    grad_rel::Float64
end

@inline function (f::GradBField)(r::AbstractVector)
    bz = f.b0_tesla * (1.0 + f.grad_rel * r[2])
    return SA[zero(bz), zero(bz), bz]
end

struct DriftCaseResult
    orb::WasmDemoCommon.BorisSamples
    ox::Vector{Float64}
    oy::Vector{Float64}
    oz::Vector{Float64}
    agc::WasmDemoCommon.GCSamples
end

function _orbit_gcs(orb::WasmDemoCommon.BorisSamples, p, ox::Vector{Float64}, oy::Vector{Float64}, oz::Vector{Float64})
    n = length(orb.ts)
    for i in 1:n
        u = SA[
            orb.xs[i], orb.ys[i], orb.zs[i],
            orb.vxs[i], orb.vys[i], orb.vzs[i],
        ]
        gc = TestParticle.get_gc(u, p)
        ox[i] = gc[1]
        oy[i] = gc[2]
        oz[i] = gc[3]
    end
    return nothing
end

function _run_curvature(
        b0_nt::Float64,
        vy0::Float64,
        t_end::Float64,
    )::DriftCaseResult
    b0_t = b0_nt * 1.0e-9
    r0 = SA[1.0, 0.0, 0.0]
    v0 = SA[0.0, vy0, 0.1]
    u0 = SA[r0[1], r0[2], r0[3], v0[1], v0[2], v0[3]]

    bfield = static_field(CurvedBField(b0_t))
    p = TestParticle.prepare(; B = bfield, species = TestParticle.Proton)
    b_mag = norm(bfield(r0))
    t_gyro = 2.0 * Float64(pi) / (abs(p.q2m) * b_mag)
    orb = boris_trace_samples(
        r0, v0, p, t_end, min(0.02, t_gyro / 40.0);
        max_nt = Int64(12_000), max_pts = Int64(900),
    )
    agc = rk4_gc_trace_samples(
        u0, p, t_end, 0.05; max_nt = Int64(1200), max_pts = Int64(600)
    )
    n = length(orb.ts)
    ox = Vector{Float64}(undef, n)
    oy = Vector{Float64}(undef, n)
    oz = Vector{Float64}(undef, n)
    _orbit_gcs(orb, p, ox, oy, oz)
    return DriftCaseResult(orb, ox, oy, oz, agc)
end

function _run_gradb(
        b0_nt::Float64,
        grad_rel::Float64,
        vy0::Float64,
        t_end::Float64,
    )::DriftCaseResult
    b0_t = b0_nt * 1.0e-9
    r0 = SA[1.0, 0.0, 0.0]
    v0 = SA[0.0, vy0, 0.1]
    u0 = SA[r0[1], r0[2], r0[3], v0[1], v0[2], v0[3]]

    efield = static_field(_ -> SA[1.0e-9, 0.0, 0.0])
    bfield = static_field(GradBField(b0_t, grad_rel))
    p = TestParticle.prepare(; E = efield, B = bfield, species = TestParticle.Proton)
    b_mag = norm(bfield(r0))
    t_gyro = 2.0 * Float64(pi) / (abs(p.q2m) * b_mag)
    orb = boris_trace_samples(
        r0, v0, p, t_end, min(0.02, t_gyro / 40.0);
        max_nt = Int64(12_000), max_pts = Int64(900),
    )
    agc = rk4_gc_trace_samples(
        u0, p, t_end, 0.05; max_nt = Int64(1200), max_pts = Int64(600)
    )
    n = length(orb.ts)
    ox = Vector{Float64}(undef, n)
    oy = Vector{Float64}(undef, n)
    oz = Vector{Float64}(undef, n)
    _orbit_gcs(orb, p, ox, oy, oz)
    return DriftCaseResult(orb, ox, oy, oz, agc)
end

function _run_case(
        is_gradb::Bool,
        b0_nt::Float64,
        grad_rel::Float64,
        vy0::Float64,
        t_end::Float64,
    )::DriftCaseResult
    return is_gradb ? _run_gradb(b0_nt, grad_rel, vy0, t_end) :
        _run_curvature(b0_nt, vy0, t_end)
end

function build_figure(
        mode::Float64,
        b0_nt::Float64,
        grad_rel::Float64,
        vy0::Float64,
        t_end::Float64,
        show_part::Float64,
        show_ogc::Float64,
        show_agc::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::WasmMakie.Figure
    is_gradb = mode >= 0.5
    res = _run_case(is_gradb, b0_nt, grad_rel, vy0, t_end)
    orb = res.orb
    ox = res.ox
    oy = res.oy
    oz = res.oz
    agc = res.agc
    title_str = is_gradb ? "Grad-B + ExB Drift Case" : "Curvature Drift Case"

    fig = WasmMakie.Figure(; size = (920.0, 480.0), fontsize = 12)

    gl_left = fig[1, 1] = WasmMakie.GridLayout()
    ax_pos = WasmMakie.Axis(gl_left[1, 1]; ylabel = "Position [m]", title = title_str)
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
        title = "3D Trajectory (Particle vs GC)",
        xlabel = "x [m]",
        ylabel = "y [m]",
        zlabel = "z [m]",
        aspect = :data,
        azimuth = az_deg * (Float64(pi) / 180.0),
        elevation = el_deg * (Float64(pi) / 180.0),
        zoom_mult = zoom_pct / 100.0,
        perspectiveness = 0.2,
    )

    if show_part > 0.5
        WasmMakie.lines!(
            ax_3d,
            orb.xs,
            orb.ys,
            orb.zs;
            color = (WasmMakie.Cycled(1), 0.55),
            linewidth = 1.2,
        )
    end
    if show_ogc > 0.5
        WasmMakie.lines!(
            ax_3d,
            ox,
            oy,
            oz;
            color = WasmMakie.Cycled(2),
            linewidth = 2.0,
        )
    end
    if show_agc > 0.5
        WasmMakie.lines!(
            ax_3d,
            agc.xs,
            agc.ys,
            agc.zs;
            color = WasmMakie.Cycled(3),
            linewidth = 2.8,
        )
    end

    return fig
end

function render_curvature_gradb(
        mode::Float64,
        b0_nt::Float64,
        grad_rel::Float64,
        vy0::Float64,
        t_end::Float64,
        show_part::Float64,
        show_ogc::Float64,
        show_agc::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::Nothing
    fig = build_figure(
        mode, b0_nt, grad_rel, vy0, t_end, show_part, show_ogc, show_agc,
        az_deg, el_deg, zoom_pct,
    )
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    res_c = _run_case(false, 10.0, 0.1, 1.0, 40.0)
    @assert res_c.orb.rel_energy_err < 1.0e-10 "Curved B Boris energy error $(res_c.orb.rel_energy_err)"
    @assert all(isfinite, res_c.ox) && all(isfinite, res_c.agc.xs)

    res_g = _run_case(true, 10.0, 0.1, 1.0, 20.0)
    @assert all(isfinite, res_g.orb.xs) && all(isfinite, res_g.ox) && all(isfinite, res_g.agc.xs)

    for m in (0.0, 1.0)
        fig = build_figure(m, 10.0, 0.1, 1.0, m < 0.5 ? 40.0 : 20.0, 1.0, 1.0, 1.0, 230.0, 22.5, 100.0)
        rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
        WasmMakie.render!(fig, rec)
        @assert length(rec.commands) > 50
    end
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC,
        render_curvature_gradb,
        ntuple(_ -> Float64, 11),
        verify_native,
        out_dir;
        source_files = [String(@__FILE__)],
        force,
    )
end

end # module
