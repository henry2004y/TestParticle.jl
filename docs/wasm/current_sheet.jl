module CurrentSheetDemo

using LinearAlgebra: norm
import Magnetostatics as MS
using StaticArrays: SVector, SA
using TestParticle
import WasmMakie
using ..WasmDemoCommon

const B0_TESLA = 20.0e-9

const SPEC = DemoSpec(
    "current_sheet",
    "Interactive Harris Current Sheet Orbit (WasmGC + WasmMakie)",
    "render_current_sheet",
    860,
    520,
    CameraSpec(230.0, 22.5, 100.0),
    ControlSpec[
        slider_spec("ek_kev", "Proton Energy Ek", 1.0, 50.0, 1.0, 8.0; unit = "keV"),
        slider_spec("bn_nt", "Normal Field Bn", 0.5, 6.0, 0.25, 2.0; unit = "nT", decimals = 2),
        slider_spec("l_re", "Sheet Thickness L", 0.15, 1.0, 0.05, 0.4; unit = "Re", decimals = 2),
        slider_spec("theta_deg", "Launch Angle θ", -85.0, 85.0, 5.0, -60.0; unit = "°"),
        slider_spec("t_dur", "Backward Span", 100.0, 600.0, 25.0, 400.0; unit = "s"),
    ],
    PresetSpec[],
)

struct HarrisPlusBn
    sheet::MS.HarrisSheet{Float64}
    bn_tesla::Float64
end

@inline function (f::HarrisPlusBn)(r::AbstractVector)
    return f.sheet(r) + SA[0.0, 0.0, f.bn_tesla]
end

function _add_harris_fieldlines!(ax::WasmMakie.Axis3, bn_nt::Float64, l_re::Float64)
    ratio = 20.0 / bn_nt
    nz = Int64(48)
    z_max = 2.0
    for x0 in (-4.0, -2.0, 0.0)
        for y0 in (-1.0, 0.0, 1.0)
            xs = Vector{Float64}(undef, nz)
            ys = Vector{Float64}(undef, nz)
            zs = Vector{Float64}(undef, nz)
            for k in 1:nz
                z = -z_max + 2.0 * z_max * Float64(k - 1) / Float64(nz - 1)
                xs[k] = x0 + ratio * l_re * log(cosh(z / l_re))
                ys[k] = y0
                zs[k] = z
            end
            WasmMakie.lines!(ax, xs, ys, zs; color = (:steelblue, 0.25), linewidth = 0.9)
        end
    end
    return nothing
end

struct CurrentSheetResult
    orb::WasmDemoCommon.BorisSamples
    xs_re::Vector{Float64}
    ys_re::Vector{Float64}
    zs_re::Vector{Float64}
    b_ratio::Vector{Float64}
end

function _trace_current_sheet(
        ek_kev::Float64,
        bn_nt::Float64,
        l_re::Float64,
        theta_deg::Float64,
        t_dur::Float64,
    )::CurrentSheetResult
    hfield = HarrisPlusBn(MS.HarrisSheet(B0_TESLA, l_re * TestParticle.Rₑ), bn_nt * 1.0e-9)
    bfield = static_field(hfield)
    p = TestParticle.prepare(; B = bfield, species = TestParticle.Proton)

    vmag = TestParticle.energy2velocity(ek_kev * 1.0e3; species = TestParticle.Proton)
    th = theta_deg * (Float64(pi) / 180.0)
    ph = 30.0 * (Float64(pi) / 180.0)
    sin_th, cos_th = sincos(th)
    sin_ph, cos_ph = sincos(ph)
    v0 = SA[vmag * cos_th, vmag * sin_th * sin_ph, vmag * sin_th * cos_ph]
    r0 = SA[TestParticle.Rₑ, 0.0, TestParticle.Rₑ]

    b_mag = norm(hfield(r0))
    t_gyro = 2.0 * Float64(pi) / (abs(p.q2m) * b_mag)
    dt_raw = min(0.05, t_gyro / 30.0)
    orb = boris_trace_samples(
        r0, v0, p, -t_dur, dt_raw;
        max_nt = Int64(20_000), max_pts = Int64(1400),
    )

    n = length(orb.xs)
    inv_re = inv(TestParticle.Rₑ)
    xs_re = Vector{Float64}(undef, n)
    ys_re = Vector{Float64}(undef, n)
    zs_re = Vector{Float64}(undef, n)
    b_ratio = Vector{Float64}(undef, n)
    for i in 1:n
        xs_re[i] = orb.xs[i] * inv_re
        ys_re[i] = orb.ys[i] * inv_re
        zs_re[i] = orb.zs[i] * inv_re
        b_ratio[i] = norm(hfield(SA[orb.xs[i], orb.ys[i], orb.zs[i]])) / B0_TESLA
    end

    return CurrentSheetResult(orb, xs_re, ys_re, zs_re, b_ratio)
end

function build_figure(
        ek_kev::Float64,
        bn_nt::Float64,
        l_re::Float64,
        theta_deg::Float64,
        t_dur::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::WasmMakie.Figure
    res = _trace_current_sheet(ek_kev, bn_nt, l_re, theta_deg, t_dur)
    xs_re = res.xs_re
    ys_re = res.ys_re
    zs_re = res.zs_re
    b_ratio = res.b_ratio

    fig = WasmMakie.Figure(; size = (860.0, 520.0), fontsize = 13)
    ax = WasmMakie.Axis3(
        fig[1, 1];
        title = "Particle trajectory near the Harris current sheet",
        xlabel = "x [Re]",
        ylabel = "y [Re]",
        zlabel = "z [Re]",
        aspect = :data,
        azimuth = az_deg * (Float64(pi) / 180.0),
        elevation = el_deg * (Float64(pi) / 180.0),
        zoom_mult = zoom_pct / 100.0,
        perspectiveness = 0.25,
    )

    _add_harris_fieldlines!(ax, bn_nt, l_re)

    ln = WasmMakie.lines!(
        ax, xs_re, ys_re, zs_re; color = b_ratio, colormap = :plasma, linewidth = 1.8
    )
    n = length(xs_re)
    WasmMakie.scatter!(
        ax,
        Float64[xs_re[1], xs_re[n]],
        Float64[ys_re[1], ys_re[n]],
        Float64[zs_re[1], zs_re[n]];
        color = Float64[b_ratio[1], b_ratio[n]],
        colormap = :plasma,
        markersize = 8.0,
        strokecolor = :black,
        strokewidth = 1.0,
    )
    WasmMakie.Colorbar(fig[1, 2], ln; label = "|B| / B0")
    return fig
end

function render_current_sheet(
        ek_kev::Float64,
        bn_nt::Float64,
        l_re::Float64,
        theta_deg::Float64,
        t_dur::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::Nothing
    fig = build_figure(ek_kev, bn_nt, l_re, theta_deg, t_dur, az_deg, el_deg, zoom_pct)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    res = _trace_current_sheet(8.0, 2.0, 0.4, -60.0, 400.0)
    @assert res.orb.rel_energy_err < 1.0e-10 "CurrentSheet energy error $(res.orb.rel_energy_err)"
    @assert all(isfinite, res.xs_re) && all(isfinite, res.b_ratio)

    fig = build_figure(8.0, 2.0, 0.4, -60.0, 400.0, 230.0, 22.5, 100.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 50
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC,
        render_current_sheet,
        ntuple(_ -> Float64, 8),
        verify_native,
        out_dir;
        source_files = [String(@__FILE__)],
        force,
    )
end

end # module
