module DipoleDemo

using LinearAlgebra: norm
using StaticArrays: SVector, SA
using TestParticle
import WasmMakie
using ..WasmDemoCommon

const MU0_OVER_4PI = 1.0e-7

@inline function dipole_B(r::SVector{3})
    x, y, z = r[1], r[2], r[3]
    r2 = muladd(x, x, muladd(y, y, z * z))
    r_mag = sqrt(r2)
    inv_r3 = inv(r2 * r_mag)
    inv_r5 = inv_r3 / r2
    m = TestParticle.BMoment_Earth
    mdotr = muladd(m[1], x, muladd(m[2], y, m[3] * z))
    return MU0_OVER_4PI * (3.0 * mdotr * inv_r5 * r - m * inv_r3)
end

const SPEC = DemoSpec(
    "dipole",
    "Interactive 3D Dipole Orbit (WasmGC + WasmMakie)",
    "render_dipole",
    860,
    520,
    CameraSpec(255.6, 22.5, 100.0),
    ControlSpec[
        slider_spec("ek", "Proton Energy Ek", 5, 100, 1, 50; unit = "MeV"),
        slider_spec("pitch", "Pitch Angle α₀", 15, 85, 1, 45; unit = "°"),
        slider_spec("lshell", "L-Shell", 1.8, 4.0, 0.1, 2.5; unit = "Re", decimals = 1),
        slider_spec("tend", "Trace Time", 1.0, 15.0, 0.5, 10.0; unit = "s", decimals = 1),
        toggle_spec("show_full", "Full Orbit (Boris)", true; group = "curves"),
        toggle_spec("show_gc", "Guiding Center (RK4)", true; group = "curves"),
    ],
    PresetSpec[],
)

function _add_earth_wireframe!(ax::WasmMakie.Axis3)
    nseg = Int64(64)
    ex = Vector{Float64}(undef, nseg)
    ey = Vector{Float64}(undef, nseg)
    ez = Vector{Float64}(undef, nseg)
    i = Int64(1)
    while i <= nseg
        th = 2.0 * Float64(pi) * Float64(i - 1) / Float64(nseg - 1)
        s, c = sincos(th)
        ex[i] = c
        ey[i] = s
        ez[i] = 0.0
        i += Int64(1)
    end
    WasmMakie.lines!(ax, ex, ey, ez; color = (:steelblue, 0.45), linewidth = 1.1)

    m = Int64(0)
    while m < Int64(4)
        phi = Float64(m) * (Float64(pi) / 4.0)
        sp, cp = sincos(phi)
        mx = Vector{Float64}(undef, nseg)
        my = Vector{Float64}(undef, nseg)
        mz = Vector{Float64}(undef, nseg)
        j = Int64(1)
        while j <= nseg
            th = 2.0 * Float64(pi) * Float64(j - 1) / Float64(nseg - 1)
            st, ct = sincos(th)
            mx[j] = ct * cp
            my[j] = ct * sp
            mz[j] = st
            j += Int64(1)
        end
        WasmMakie.lines!(ax, mx, my, mz; color = (:steelblue, 0.35), linewidth = 0.9)
        m += Int64(1)
    end
    return nothing
end

function _add_dipole_fieldlines!(ax::WasmMakie.Axis3, l_shell::Float64)
    nphi = Int64(10)
    nlat = Int64(64)
    lat_max = acos(sqrt(min(1.0, 1.0 / l_shell)))
    ip = Int64(1)
    while ip <= nphi
        phi = 2.0 * Float64(pi) * Float64(ip - 1) / Float64(nphi)
        sp, cp = sincos(phi)
        fx = Vector{Float64}(undef, nlat)
        fy = Vector{Float64}(undef, nlat)
        fz = Vector{Float64}(undef, nlat)
        il = Int64(1)
        while il <= nlat
            frac = Float64(il - 1) / Float64(nlat - 1)
            lat = -lat_max + 2.0 * lat_max * frac
            sl, cl = sincos(lat)
            r = l_shell * cl * cl
            fx[il] = r * cl * cp
            fy[il] = r * cl * sp
            fz[il] = r * sl
            il += Int64(1)
        end
        WasmMakie.lines!(ax, fx, fy, fz; color = (:tomato, 0.3), linewidth = 0.9)
        ip += Int64(1)
    end
    return nothing
end

@inline function _initial_problem(ek_mev::Float64, pitch_deg::Float64, l_shell::Float64)
    field = static_field(dipole_B)
    p = TestParticle.prepare(; B = field, species = TestParticle.Proton)
    v_mag = TestParticle.energy2velocity(ek_mev * 1.0e6; species = TestParticle.Proton)
    alpha = pitch_deg * (Float64(pi) / 180.0)
    r0 = TestParticle.sph2cart(l_shell * TestParticle.Rₑ, Float64(pi) / 2.0, 0.0)
    v0 = TestParticle.sph2cart(v_mag, alpha, 0.0)
    return p, r0, v0
end

function build_figure(
        ek_mev::Float64,
        pitch_deg::Float64,
        l_shell::Float64,
        t_end::Float64,
        show_full::Float64,
        show_gc::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::WasmMakie.Figure
    p, r0, v0 = _initial_problem(ek_mev, pitch_deg, l_shell)
    b_eq = norm(dipole_B(r0))
    t_gyro = 2.0 * Float64(pi) / (abs(p.q2m) * b_eq)
    dt_raw = min(1.0e-4, t_gyro / 25.0)
    inv_re = inv(TestParticle.Rₑ)

    lim = max(2.5, l_shell + 0.3)
    lim_z = max(1.0, 0.55 * l_shell)

    fig = WasmMakie.Figure(; size = (860.0, 520.0), fontsize = 14)
    ax = WasmMakie.Axis3(
        fig[1, 1];
        title = "Proton trajectory in Earth's dipole field",
        xlabel = "x [Re]",
        ylabel = "y [Re]",
        zlabel = "z [Re]",
        aspect = :data,
        azimuth = az_deg * (Float64(pi) / 180.0),
        elevation = el_deg * (Float64(pi) / 180.0),
        zoom_mult = zoom_pct / 100.0,
        perspectiveness = 0.25,
        limits = (-lim, lim, -lim, lim, -lim_z, lim_z),
    )

    _add_earth_wireframe!(ax)
    _add_dipole_fieldlines!(ax, l_shell)

    do_full = show_full > 0.5
    do_gc = show_gc > 0.5

    if do_full
        orb = boris_trace_samples(r0, v0, p, t_end, dt_raw; max_pts = Int64(1600))
        n = length(orb.xs)
        xs_re = Float64[orb.xs[i] * inv_re for i in 1:n]
        ys_re = Float64[orb.ys[i] * inv_re for i in 1:n]
        zs_re = Float64[orb.zs[i] * inv_re for i in 1:n]
        if do_gc
            WasmMakie.lines!(
                ax,
                xs_re,
                ys_re,
                zs_re;
                color = WasmMakie.Cycled(1),
                linewidth = 1.1,
            )
        else
            b_ratio = Float64[
                norm(dipole_B(SA[orb.xs[i], orb.ys[i], orb.zs[i]])) / b_eq for i in 1:n
            ]
            ln_full = WasmMakie.lines!(
                ax,
                xs_re,
                ys_re,
                zs_re;
                color = b_ratio,
                colormap = :plasma,
                linewidth = 1.5,
            )
            WasmMakie.Colorbar(fig[1, 2], ln_full; label = "|B| / B_eq")
        end
    end

    if do_gc
        u0 = SA[r0[1], r0[2], r0[3], v0[1], v0[2], v0[3]]
        gc = rk4_gc_trace_samples(u0, p, t_end, 0.005; max_nt = Int64(2000), max_pts = Int64(1000))
        n = length(gc.xs)
        xgc_re = Float64[gc.xs[i] * inv_re for i in 1:n]
        ygc_re = Float64[gc.ys[i] * inv_re for i in 1:n]
        zgc_re = Float64[gc.zs[i] * inv_re for i in 1:n]
        inv_adia = Vector{Float64}(undef, n)
        for i in 1:n
            r = SA[gc.xs[i], gc.ys[i], gc.zs[i]]
            adia = TestParticle.get_adiabaticity(
                r, p.B, p.q, p.m, gc.mus[i], gc.ts[i]; vpar = gc.vpars[i]
            )
            inv_adia[i] = (isfinite(adia) && adia > 1.0e-12) ? (1.0 / adia) : 0.0
        end
        l_gc = WasmMakie.lines!(
            ax,
            xgc_re,
            ygc_re,
            zgc_re;
            color = inv_adia,
            colormap = :plasma,
            linewidth = 3.0,
        )
        WasmMakie.Colorbar(fig[1, 2], l_gc; label = "Curvature Radius / Gyroradius")
    end

    return fig
end

function render_dipole(
        ek_mev::Float64,
        pitch_deg::Float64,
        l_shell::Float64,
        t_end::Float64,
        show_full::Float64,
        show_gc::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::Nothing
    fig = build_figure(
        ek_mev, pitch_deg, l_shell, t_end, show_full, show_gc, az_deg, el_deg, zoom_pct
    )
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    p, r0, v0 = _initial_problem(50.0, 45.0, 2.5)
    b_eq = norm(dipole_B(r0))
    t_gyro = 2.0 * Float64(pi) / (abs(p.q2m) * b_eq)
    orb = boris_trace_samples(r0, v0, p, 10.0, min(1.0e-4, t_gyro / 25.0))
    @assert orb.rel_energy_err < 1.0e-10 "FullOrbit energy error $(orb.rel_energy_err)"
    @assert orb.min_r / TestParticle.Rₑ > 1.0 "FullOrbit hit Earth"

    u0 = SA[r0[1], r0[2], r0[3], v0[1], v0[2], v0[3]]
    gc = rk4_gc_trace_samples(u0, p, 10.0, 0.005; max_nt = Int64(2000))
    @assert gc.rel_energy_err < 1.0e-5 "GC energy error $(gc.rel_energy_err)"
    @assert gc.min_r / TestParticle.Rₑ > 1.0 "GC hit Earth"

    fig = build_figure(50.0, 45.0, 2.5, 10.0, 1.0, 1.0, 255.6, 22.5, 100.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 50
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC,
        render_dipole,
        ntuple(_ -> Float64, 9),
        verify_native,
        out_dir;
        source_files = [String(@__FILE__)],
        force,
    )
end

end # module
