module ZPinchDemo

using LinearAlgebra: norm
import Magnetostatics as MS
using StaticArrays: SVector, SA
using TestParticle
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "zpinch",
    "Interactive Z-Pinch Confinement & Drift (WasmGC + WasmMakie)",
    "render_zpinch",
    860,
    520,
    CameraSpec(225.0, 22.5, 100.0),
    ControlSpec[
        slider_spec("i_ma", "Pinch Current I", 0.2, 2.0, 0.1, 1.0; unit = "MA", decimals = 2),
        slider_spec("a_wire", "Wire Radius a", 0.05, 0.2, 0.01, 0.1; unit = "m", decimals = 2),
        slider_spec("vy_in", "Inner vy", 0.5, 5.0, 0.25, 2.0; unit = "10⁵ m/s", decimals = 2),
        slider_spec("vy_out", "Outer vy", 2.0, 15.0, 0.5, 10.0; unit = "10⁵ m/s", decimals = 1),
        slider_spec("t_us", "Trace Time", 2.0, 20.0, 1.0, 10.0; unit = "μs"),
    ],
    PresetSpec[],
)

struct ZPinchB
    i_amp::Float64
    a_wire::Float64
end

@inline function (f::ZPinchB)(r::AbstractVector)
    return MS.getB_zpinch(r[1], r[2], r[3], f.i_amp, f.a_wire)
end

struct ZPinchResult
    orb_in::WasmDemoCommon.BorisSamples
    orb_out::WasmDemoCommon.BorisSamples
end

function _trace_zpinch(
        i_ma::Float64,
        a_wire::Float64,
        vy_in::Float64,
        vy_out::Float64,
        t_us::Float64,
    )::ZPinchResult
    bfunc = ZPinchB(i_ma * 1.0e6, a_wire)
    bfield = static_field(bfunc)
    p = TestParticle.prepare(; B = bfield, species = TestParticle.Proton)

    r0_in = SA[0.5 * a_wire, 0.0, 0.0]
    v0_in = SA[0.0, vy_in * 1.0e5, 1.0e5]
    r0_out = SA[2.0 * a_wire, 0.0, 0.0]
    v0_out = SA[0.0, vy_out * 1.0e5, 1.0e5]

    t_end = t_us * 1.0e-6
    b_in = max(norm(bfunc(r0_in)), 1.0e-6)
    b_out = max(norm(bfunc(r0_out)), 1.0e-6)
    dt_in = 2.0 * Float64(pi) / (abs(p.q2m) * b_in) / 16.0
    dt_out = 2.0 * Float64(pi) / (abs(p.q2m) * b_out) / 16.0

    orb_in = boris_trace_samples(
        r0_in, v0_in, p, t_end, dt_in; max_nt = Int64(10_000), max_pts = Int64(1000)
    )
    orb_out = boris_trace_samples(
        r0_out, v0_out, p, t_end, dt_out; max_nt = Int64(10_000), max_pts = Int64(1000)
    )
    return ZPinchResult(orb_in, orb_out)
end

function _add_wire_cylinder!(ax::WasmMakie.Axis3, a_wire::Float64, z_min::Float64, z_max::Float64)
    nseg = Int64(64)
    wx = Vector{Float64}(undef, nseg)
    wy = Vector{Float64}(undef, nseg)
    wz0 = fill(z_min, nseg)
    wz1 = fill(z_max, nseg)
    for k in 1:nseg
        th = 2.0 * Float64(pi) * Float64(k - 1) / Float64(nseg - 1)
        s, c = sincos(th)
        wx[k] = a_wire * c
        wy[k] = a_wire * s
    end
    WasmMakie.lines!(ax, wx, wy, wz0; color = (:gray, 0.5), linewidth = 1.0)
    WasmMakie.lines!(ax, wx, wy, wz1; color = (:gray, 0.5), linewidth = 1.0)
    for k in 1:8:nseg
        WasmMakie.lines!(
            ax, Float64[wx[k], wx[k]], Float64[wy[k], wy[k]], Float64[z_min, z_max];
            color = (:gray, 0.35), linewidth = 0.8,
        )
    end
    return nothing
end

function build_figure(
        i_ma::Float64,
        a_wire::Float64,
        vy_in::Float64,
        vy_out::Float64,
        t_us::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::WasmMakie.Figure
    res = _trace_zpinch(i_ma, a_wire, vy_in, vy_out, t_us)
    z_min = min(minimum(res.orb_in.zs), minimum(res.orb_out.zs))
    z_max = max(maximum(res.orb_in.zs), maximum(res.orb_out.zs))

    fig = WasmMakie.Figure(; size = (860.0, 520.0), fontsize = 13)
    ax = WasmMakie.Axis3(
        fig[1, 1];
        title = "Z-Pinch Protons (Blue: r < a, Red: r > a)",
        xlabel = "x [m]",
        ylabel = "y [m]",
        zlabel = "z [m]",
        aspect = :data,
        azimuth = az_deg * (Float64(pi) / 180.0),
        elevation = el_deg * (Float64(pi) / 180.0),
        zoom_mult = zoom_pct / 100.0,
        perspectiveness = 0.25,
    )
    _add_wire_cylinder!(ax, a_wire, z_min, z_max)
    WasmMakie.lines!(
        ax, res.orb_in.xs, res.orb_in.ys, res.orb_in.zs;
        color = :blue, linewidth = 1.8,
    )
    WasmMakie.lines!(
        ax, res.orb_out.xs, res.orb_out.ys, res.orb_out.zs;
        color = :red, linewidth = 1.8,
    )
    return fig
end

function render_zpinch(
        i_ma::Float64,
        a_wire::Float64,
        vy_in::Float64,
        vy_out::Float64,
        t_us::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::Nothing
    fig = build_figure(i_ma, a_wire, vy_in, vy_out, t_us, az_deg, el_deg, zoom_pct)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    res = _trace_zpinch(1.0, 0.1, 2.0, 10.0, 10.0)
    @assert res.orb_in.rel_energy_err < 1.0e-9 "Inner err $(res.orb_in.rel_energy_err)"
    @assert res.orb_out.rel_energy_err < 1.0e-9 "Outer err $(res.orb_out.rel_energy_err)"
    @assert all(isfinite, res.orb_in.xs) && all(isfinite, res.orb_out.xs)

    fig = build_figure(1.0, 0.1, 2.0, 10.0, 10.0, 225.0, 22.5, 100.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 50
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC,
        render_zpinch,
        ntuple(_ -> Float64, 8),
        verify_native,
        out_dir;
        source_files = [String(@__FILE__)],
        force,
    )
end

end # module
