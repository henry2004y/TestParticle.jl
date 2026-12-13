module XLineDemo

using LinearAlgebra: norm
using StaticArrays: SVector, SA
using TestParticle
import WasmMakie
using ..WasmDemoCommon

const B0_TESLA = 20.0e-9

const SPEC = DemoSpec(
    "x_line",
    "Interactive Reconnection X-Line Orbit (WasmGC + WasmMakie)",
    "render_x_line",
    920,
    500,
    CameraSpec(230.0, 22.5, 100.0),
    ControlSpec[
        toggle_spec("species_e", "Electron (off = Proton)", false),
        slider_spec("ek_kev", "Initial Energy Ek", 0.2, 10.0, 0.2, 1.0; unit = "keV", decimals = 1),
        slider_spec("er_mv", "Reconnection Ey", 0.0, 0.5, 0.02, 0.1; unit = "mV/m", decimals = 2),
        slider_spec("bn_nt", "Normal Gradient Bn", 0.2, 4.0, 0.2, 1.0; unit = "nT", decimals = 1),
        slider_spec("l_re", "Sheet Thickness L", 0.2, 1.0, 0.05, 0.5; unit = "Re", decimals = 2),
        slider_spec("t_end", "Trace Time", 5.0, 120.0, 5.0, 100.0; unit = "s"),
    ],
    PresetSpec[
        PresetSpec(
            "proton",
            "Proton (1 keV, 100 s)",
            ["species_e" => 0.0, "ek_kev" => 1.0, "er_mv" => 0.1, "bn_nt" => 1.0, "l_re" => 0.5, "t_end" => 100.0],
        ),
        PresetSpec(
            "electron",
            "Electron (1 keV, 15 s)",
            ["species_e" => 1.0, "ek_kev" => 1.0, "er_mv" => 0.1, "bn_nt" => 1.0, "l_re" => 0.5, "t_end" => 15.0],
        ),
    ],
)

struct XLineBField
    b0::Float64
    bn::Float64
    l::Float64
end

@inline function (f::XLineBField)(r::AbstractVector)
    return SA[f.b0 * tanh(r[3] / f.l), 0.0, f.bn * r[1] / f.l]
end

struct ConstVecField
    val::SVector{3, Float64}
end

@inline (f::ConstVecField)(::AbstractVector) = f.val

struct XLineResult
    orb::WasmDemoCommon.BorisSamples
    xs_re::Vector{Float64}
    ys_re::Vector{Float64}
    zs_re::Vector{Float64}
    ek_kev::Vector{Float64}
end

function _trace_xline(
        is_e::Bool,
        ek0_kev::Float64,
        er_mv::Float64,
        bn_nt::Float64,
        l_re::Float64,
        t_end::Float64,
    )::XLineResult
    l_m = l_re * TestParticle.Rₑ
    b_func = XLineBField(B0_TESLA, bn_nt * 1.0e-9, l_m)
    bfield = static_field(b_func)
    efield = static_field(ConstVecField(SA[0.0, er_mv * 1.0e-3, 0.0]))

    q = is_e ? TestParticle.Electron.q : TestParticle.Proton.q
    m = is_e ? TestParticle.Electron.m : TestParticle.Proton.m
    p = TestParticle.prepare(; E = efield, B = bfield, q, m)

    c_val = TestParticle.c
    ek_j = ek0_kev * 1.0e3 * abs(q)
    gamma0 = 1.0 + ek_j / (m * c_val * c_val)
    v_mag = c_val * sqrt(max(0.0, 1.0 - inv(gamma0 * gamma0)))
    r0 = SA[-TestParticle.Rₑ, 0.0, 0.1 * TestParticle.Rₑ]
    v0 = SA[v_mag, 0.0, 0.0]

    b_mag = max(norm(b_func(r0)), 1.0e-12)
    t_gyro = 2.0 * Float64(pi) / (abs(p.q2m) * b_mag)
    dt_raw = min(0.05, t_gyro / 25.0)
    orb = boris_trace_samples(
        r0, v0, p, t_end, dt_raw;
        max_nt = Int64(25_000), max_pts = Int64(1500),
    )

    n = length(orb.ts)
    inv_re = inv(TestParticle.Rₑ)
    xs_re = Vector{Float64}(undef, n)
    ys_re = Vector{Float64}(undef, n)
    zs_re = Vector{Float64}(undef, n)
    ek_kev_arr = Vector{Float64}(undef, n)
    ke_scale = 0.5 * m / (abs(q) * 1.0e3)
    for i in 1:n
        xs_re[i] = orb.xs[i] * inv_re
        ys_re[i] = orb.ys[i] * inv_re
        zs_re[i] = orb.zs[i] * inv_re
        v2 = orb.vxs[i]^2 + orb.vys[i]^2 + orb.vzs[i]^2
        ek_kev_arr[i] = ke_scale * v2
    end

    return XLineResult(orb, xs_re, ys_re, zs_re, ek_kev_arr)
end

function _add_xline_separatrix!(ax::WasmMakie.Axis3, bn_nt::Float64, l_re::Float64)
    scale = sqrt((B0_TESLA / (bn_nt * 1.0e-9)) * 2.0) * l_re
    nz = Int64(81)
    z_max = 1.2
    xs1 = Vector{Float64}(undef, nz)
    xs2 = Vector{Float64}(undef, nz)
    ys0 = zeros(Float64, nz)
    zs = Vector{Float64}(undef, nz)
    for k in 1:nz
        z = -z_max + 2.0 * z_max * Float64(k - 1) / Float64(nz - 1)
        xmag = scale * sqrt(max(0.0, log(cosh(z / l_re))))
        xs1[k] = xmag
        xs2[k] = -xmag
        zs[k] = z
    end
    WasmMakie.lines!(ax, xs1, ys0, zs; color = (:steelblue, 0.45), linewidth = 1.1)
    WasmMakie.lines!(ax, xs2, ys0, zs; color = (:steelblue, 0.45), linewidth = 1.1)
    return nothing
end

function build_figure(
        species_e::Float64,
        ek_kev::Float64,
        er_mv::Float64,
        bn_nt::Float64,
        l_re::Float64,
        t_end::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::WasmMakie.Figure
    is_e = species_e > 0.5
    res = _trace_xline(is_e, ek_kev, er_mv, bn_nt, l_re, t_end)
    label_str = is_e ? "Electron Trajectory" : "Proton Trajectory"

    fig = WasmMakie.Figure(; size = (920.0, 500.0), fontsize = 13)
    ax3 = WasmMakie.Axis3(
        fig[1, 1];
        title = label_str * " at X-Line",
        xlabel = "x [Re]",
        ylabel = "y [Re]",
        zlabel = "z [Re]",
        aspect = :data,
        azimuth = az_deg * (Float64(pi) / 180.0),
        elevation = el_deg * (Float64(pi) / 180.0),
        zoom_mult = zoom_pct / 100.0,
        perspectiveness = 0.25,
    )
    _add_xline_separatrix!(ax3, bn_nt, l_re)
    ln = WasmMakie.lines!(
        ax3, res.xs_re, res.ys_re, res.zs_re;
        color = res.ek_kev, colormap = :plasma, linewidth = 1.8,
    )
    n = length(res.xs_re)
    WasmMakie.scatter!(
        ax3,
        Float64[res.xs_re[1], res.xs_re[n]],
        Float64[res.ys_re[1], res.ys_re[n]],
        Float64[res.zs_re[1], res.zs_re[n]];
        color = Float64[res.ek_kev[1], res.ek_kev[n]],
        colormap = :plasma,
        markersize = 7.5,
        strokecolor = :black,
        strokewidth = 1.0,
    )
    WasmMakie.Colorbar(fig[1, 2], ln; label = "Energy [keV]")

    ax_e = WasmMakie.Axis(
        fig[1, 3];
        title = "Kinetic Energy Gain",
        xlabel = "Time [s]",
        ylabel = "Ek [keV]",
    )
    WasmMakie.lines!(ax_e, res.orb.ts, res.ek_kev; color = :darkorange, linewidth = 1.8)
    return fig
end

function render_x_line(
        species_e::Float64,
        ek_kev::Float64,
        er_mv::Float64,
        bn_nt::Float64,
        l_re::Float64,
        t_end::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::Nothing
    fig = build_figure(species_e, ek_kev, er_mv, bn_nt, l_re, t_end, az_deg, el_deg, zoom_pct)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    for (is_e, t_end) in ((false, 100.0), (true, 15.0))
        res = _trace_xline(is_e, 1.0, 0.1, 1.0, 0.5, t_end)
        @assert all(isfinite, res.xs_re) && all(isfinite, res.ek_kev)
        @assert res.ek_kev[end] > res.ek_kev[1]
        fig = build_figure(is_e ? 1.0 : 0.0, 1.0, 0.1, 1.0, 0.5, t_end, 230.0, 22.5, 100.0)
        rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
        WasmMakie.render!(fig, rec)
        @assert length(rec.commands) > 50
    end
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC,
        render_x_line,
        ntuple(_ -> Float64, 9),
        verify_native,
        out_dir;
        source_files = [String(@__FILE__)],
        force,
    )
end

end # module
