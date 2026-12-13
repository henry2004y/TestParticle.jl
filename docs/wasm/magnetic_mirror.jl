module MagneticMirrorDemo

using LinearAlgebra: norm, ⋅
import Magnetostatics as MS
using StaticArrays: SVector, SA
using TestParticle
import WasmMakie
using ..WasmDemoCommon

const MIRROR_DIST = 10.0
const MIRROR_RADIUS = 4.0

const SPEC = DemoSpec(
    "magnetic_mirror",
    "Interactive Magnetic Mirror & Adiabatic Invariant (WasmGC + WasmMakie)",
    "render_magnetic_mirror",
    920,
    560,
    CameraSpec(162.0, 18.0, 100.0),
    ControlSpec[
        slider_spec("pitch", "Pitch Angle α₀", 15, 85, 1, 70; unit = "°"),
        slider_spec("v_pct_c", "Speed", 0.1, 0.8, 0.05, 0.4; unit = "% c", decimals = 2),
        slider_spec("in_cur", "Coil Current I·N", 400, 1600, 50, 900; unit = "A"),
        slider_spec("tend_us", "Trace Time", 10.0, 80.0, 5.0, 50.0; unit = "us"),
        toggle_spec("show_full", "Full Orbit (Boris)", true; group = "curves"),
        toggle_spec("show_gc", "Guiding Center (RK4)", true; group = "curves"),
    ],
    PresetSpec[
        PresetSpec(
            "trapped",
            "Trapped (α₀ = 70°)",
            ["pitch" => 70.0, "v_pct_c" => 0.4, "in_cur" => 900.0, "tend_us" => 50.0],
        ),
        PresetSpec(
            "escaped",
            "Loss Cone (α₀ = 20°)",
            ["pitch" => 20.0, "v_pct_c" => 0.4, "in_cur" => 900.0, "tend_us" => 50.0],
        ),
    ],
)

struct MirrorField
    i_n::Float64
end

@inline function (f::MirrorField)(r::AbstractVector)
    return MS.getB_mirror(r[1], r[2], r[3], MIRROR_DIST, MIRROR_RADIUS, f.i_n)
end

@inline _escaped_mirror(r::SVector{3, Float64})::Bool = abs(r[3]) > 7.5 ||
    (r[1]^2 + r[2]^2) > 36.0

function _add_mirror_coils!(ax::WasmMakie.Axis3)
    nseg = Int64(72)
    cx = Vector{Float64}(undef, nseg)
    cy = Vector{Float64}(undef, nseg)
    cz_pos = Vector{Float64}(undef, nseg)
    cz_neg = Vector{Float64}(undef, nseg)
    z_half = MIRROR_DIST / 2.0
    for i in 1:nseg
        th = 2.0 * Float64(pi) * Float64(i - 1) / Float64(nseg - 1)
        s, c = sincos(th)
        cx[i] = MIRROR_RADIUS * c
        cy[i] = MIRROR_RADIUS * s
        cz_pos[i] = z_half
        cz_neg[i] = -z_half
    end
    WasmMakie.lines!(ax, cx, cy, cz_pos; color = :red, linewidth = 1.6)
    WasmMakie.lines!(ax, cx, cy, cz_neg; color = :red, linewidth = 1.6)
    return nothing
end

struct MirrorResult
    orb::WasmDemoCommon.BorisSamples
    gc::WasmDemoCommon.GCSamples
    t_us::Vector{Float64}
    b_mt::Vector{Float64}
    v_perp_kms::Vector{Float64}
    mu_diag::Vector{Float64}
end

function _trace_mirror(
        pitch_deg::Float64,
        v_pct_c::Float64,
        in_cur::Float64,
        tend_us::Float64,
    )::MirrorResult
    mfield = MirrorField(in_cur)
    bfield = static_field(mfield)
    p = TestParticle.prepare(; B = bfield, species = TestParticle.Electron)

    r0 = SA[0.8, 0.8, 0.0]
    b0 = mfield(r0)
    b0_mag = norm(b0)
    bhat = b0 / b0_mag
    e1 = TestParticle._unit_perp_vectors(bhat)[1]

    alpha = pitch_deg * (Float64(pi) / 180.0)
    sin_a, cos_a = sincos(alpha)
    v_mag = v_pct_c * 0.01 * TestParticle.c
    v0 = v_mag * (sin_a * e1 + cos_a * bhat)

    t_end = tend_us * 1.0e-6
    t_gyro = 2.0 * Float64(pi) / (abs(p.q2m) * b0_mag)
    dt_raw = min(3.0e-9, t_gyro / 25.0)

    orb = boris_trace_samples(
        r0, v0, p, t_end, dt_raw;
        max_nt = Int64(20_000), max_pts = Int64(900), stop_fn = _escaped_mirror,
    )

    u0 = SA[r0[1], r0[2], r0[3], v0[1], v0[2], v0[3]]
    gc = rk4_gc_trace_samples(
        u0, p, t_end, 1.0e-7;
        max_nt = Int64(800), max_pts = Int64(500), stop_fn = _escaped_mirror,
    )

    n = length(orb.ts)
    t_us = Vector{Float64}(undef, n)
    b_mt = Vector{Float64}(undef, n)
    v_perp_kms = Vector{Float64}(undef, n)
    mu_diag = Vector{Float64}(undef, n)

    for i in 1:n
        t_us[i] = orb.ts[i] * 1.0e6
        b_vec = mfield(SA[orb.xs[i], orb.ys[i], orb.zs[i]])
        b_mag = norm(b_vec)
        bh = b_vec / b_mag
        v_vec = SA[orb.vxs[i], orb.vys[i], orb.vzs[i]]
        vp_vec = v_vec - (v_vec ⋅ bh) * bh
        vp = norm(vp_vec)
        b_mt[i] = b_mag * 1.0e3
        v_perp_kms[i] = vp * 1.0e-3
        mu_diag[i] = (vp * vp) / b_mag
    end

    return MirrorResult(orb, gc, t_us, b_mt, v_perp_kms, mu_diag)
end

function build_figure(
        pitch_deg::Float64,
        v_pct_c::Float64,
        in_cur::Float64,
        tend_us::Float64,
        show_full::Float64,
        show_gc::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::WasmMakie.Figure
    res = _trace_mirror(pitch_deg, v_pct_c, in_cur, tend_us)
    orb = res.orb
    gc = res.gc
    t_us = res.t_us
    b_mt = res.b_mt
    v_perp_kms = res.v_perp_kms
    mu_diag = res.mu_diag

    fig = WasmMakie.Figure(; size = (920.0, 560.0), fontsize = 12)
    ax1 = WasmMakie.Axis3(
        fig[1:3, 1];
        title = "Magnetic Mirror",
        xlabel = "x [m]",
        ylabel = "y [m]",
        zlabel = "z [m]",
        aspect = :data,
        azimuth = az_deg * (Float64(pi) / 180.0),
        elevation = el_deg * (Float64(pi) / 180.0),
        zoom_mult = zoom_pct / 100.0,
        perspectiveness = 0.2,
        limits = (-4.5, 4.5, -4.5, 4.5, -6.5, 6.5),
    )

    _add_mirror_coils!(ax1)
    if show_full > 0.5
        WasmMakie.lines!(
            ax1, orb.xs, orb.ys, orb.zs; color = WasmMakie.Cycled(1), linewidth = 1.2
        )
    end
    if show_gc > 0.5
        WasmMakie.lines!(ax1, gc.xs, gc.ys, gc.zs; color = :red, linewidth = 2.4)
    end

    ax2 = WasmMakie.Axis(fig[1, 2]; ylabel = "|B| [mT]", title = "Field & Adiabatic Invariant")
    WasmMakie.lines!(ax2, t_us, b_mt; linewidth = 1.4)
    WasmMakie.hidexdecorations!(ax2; grid = false)

    ax3 = WasmMakie.Axis(fig[2, 2]; ylabel = "v_perp [km/s]")
    WasmMakie.lines!(ax3, t_us, v_perp_kms; linewidth = 1.4)
    WasmMakie.hidexdecorations!(ax3; grid = false)

    ax4 = WasmMakie.Axis(fig[3, 2]; xlabel = "Time [us]", ylabel = "v_perp^2 / |B|")
    WasmMakie.lines!(ax4, t_us, mu_diag; linewidth = 1.4)

    WasmMakie.linkxaxes!(ax2, ax3, ax4)
    WasmMakie.colsize!(fig.layout, 1, WasmMakie.Relative(0.56))
    return fig
end

function render_magnetic_mirror(
        pitch_deg::Float64,
        v_pct_c::Float64,
        in_cur::Float64,
        tend_us::Float64,
        show_full::Float64,
        show_gc::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::Nothing
    fig = build_figure(
        pitch_deg, v_pct_c, in_cur, tend_us, show_full, show_gc, az_deg, el_deg, zoom_pct
    )
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    res_trap = _trace_mirror(70.0, 0.4, 900.0, 50.0)
    @assert res_trap.orb.rel_energy_err < 1.0e-10 "Mirror Boris energy error $(res_trap.orb.rel_energy_err)"
    @assert res_trap.gc.rel_energy_err < 1.0e-5 "Mirror GC energy error $(res_trap.gc.rel_energy_err)"
    @assert maximum(abs, res_trap.orb.zs) < 5.0 "Expected trapped orbit at 70 deg"

    res_esc = _trace_mirror(20.0, 0.4, 900.0, 50.0)
    @assert maximum(abs, res_esc.orb.zs) > 5.0 "Expected escaped orbit at 20 deg"

    fig = build_figure(70.0, 0.4, 900.0, 50.0, 1.0, 1.0, 162.0, 18.0, 100.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 50
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC,
        render_magnetic_mirror,
        ntuple(_ -> Float64, 9),
        verify_native,
        out_dir;
        source_files = [String(@__FILE__)],
        force,
    )
end

end # module
