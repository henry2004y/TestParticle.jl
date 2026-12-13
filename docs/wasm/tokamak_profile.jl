module TokamakProfileDemo

using LinearAlgebra: norm
import Magnetostatics as MS
using StaticArrays: SVector, SA
using TestParticle
import WasmMakie
using ..WasmDemoCommon

const R0_MAJOR = 6.2
const A_MINOR = 2.0

const SPEC = DemoSpec(
    "tokamak_profile",
    "Interactive Tokamak Passing & Banana Orbits (WasmGC + WasmMakie)",
    "render_tokamak_profile",
    920,
    520,
    CameraSpec(225.0, 25.0, 100.0),
    ControlSpec[
        slider_spec("vy_m6", "Initial vy", 0.5, 4.0, 0.05, 2.15; unit = "10⁶ m/s", decimals = 2),
        slider_spec("vz_m6", "Initial vz", 1.0, 7.0, 0.1, 3.1; unit = "10⁶ m/s", decimals = 2),
        slider_spec("r0_m", "Launch Radius R₀", 6.3, 7.8, 0.05, 7.36; unit = "m", decimals = 2),
        slider_spec("b_t", "On-axis Bζ0", 3.0, 8.0, 0.1, 5.3; unit = "T", decimals = 1),
        slider_spec("t_us", "Trace Time", 10.0, 60.0, 5.0, 40.0; unit = "μs"),
    ],
    PresetSpec[
        PresetSpec(
            "passing",
            "Passing Particle",
            ["vy_m6" => 2.15, "vz_m6" => 3.1, "r0_m" => 7.36, "b_t" => 5.3, "t_us" => 40.0],
        ),
        PresetSpec(
            "banana",
            "Trapped Banana Orbit",
            ["vy_m6" => 1.15, "vz_m6" => 5.1, "r0_m" => 6.65, "b_t" => 5.3, "t_us" => 40.0],
        ),
    ],
)

@inline _q_profile(nr::Float64) = nr * nr + 2.0 * nr + 0.5

struct TokamakProfileB
    b_t::Float64
end

@inline function (f::TokamakProfileB)(r::AbstractVector)
    return MS.getB_tokamak_profile(r[1], r[2], r[3], _q_profile, A_MINOR, R0_MAJOR, f.b_t)
end

struct TokamakResult
    orb::WasmDemoCommon.BorisSamples
    rmaj::Vector{Float64}
end

function _trace_tokamak(
        vy_m6::Float64,
        vz_m6::Float64,
        r0_m::Float64,
        b_t::Float64,
        t_us::Float64,
    )::TokamakResult
    bfunc = TokamakProfileB(b_t)
    bfield = static_field(bfunc)
    p = TestParticle.prepare(; B = bfield, species = TestParticle.Proton)

    r0 = SA[r0_m, 0.0, 0.0]
    v0 = SA[0.0, vy_m6 * 1.0e6, vz_m6 * 1.0e6]
    t_end = t_us * 1.0e-6

    b_mag = norm(bfunc(r0))
    t_gyro = 2.0 * Float64(pi) / (abs(p.q2m) * b_mag)
    orb = boris_trace_samples(
        r0, v0, p, t_end, t_gyro / 8.0;
        max_nt = Int64(25_000), max_pts = Int64(1800),
    )

    n = length(orb.xs)
    rmaj = Vector{Float64}(undef, n)
    for i in 1:n
        rmaj[i] = hypot(orb.xs[i], orb.ys[i])
    end
    return TokamakResult(orb, rmaj)
end

function _add_torus_wireframe!(ax::WasmMakie.Axis3)
    nseg = Int64(48)
    nring = Int64(8)
    for ir in 1:nring
        zeta = 2.0 * Float64(pi) * Float64(ir - 1) / Float64(nring)
        sz, cz = sincos(zeta)
        px = Vector{Float64}(undef, nseg)
        py = Vector{Float64}(undef, nseg)
        pz = Vector{Float64}(undef, nseg)
        for k in 1:nseg
            th = 2.0 * Float64(pi) * Float64(k - 1) / Float64(nseg - 1)
            st, ct = sincos(th)
            rad = R0_MAJOR + A_MINOR * ct
            px[k] = rad * cz
            py[k] = rad * sz
            pz[k] = A_MINOR * st
        end
        WasmMakie.lines!(ax, px, py, pz; color = (:steelblue, 0.25), linewidth = 0.8)
    end
    for th in (-Float64(pi) / 2, 0.0, Float64(pi) / 2, Float64(pi))
        st, ct = sincos(th)
        rad = R0_MAJOR + A_MINOR * ct
        z = A_MINOR * st
        px = Vector{Float64}(undef, nseg)
        py = Vector{Float64}(undef, nseg)
        pz = Vector{Float64}(undef, nseg)
        for k in 1:nseg
            zeta = 2.0 * Float64(pi) * Float64(k - 1) / Float64(nseg - 1)
            sz, cz = sincos(zeta)
            px[k] = rad * cz
            py[k] = rad * sz
            pz[k] = z
        end
        WasmMakie.lines!(ax, px, py, pz; color = (:steelblue, 0.2), linewidth = 0.8)
    end
    return nothing
end

function _add_poloidal_boundary!(ax::WasmMakie.Axis)
    nseg = Int64(64)
    rb = Vector{Float64}(undef, nseg)
    zb = Vector{Float64}(undef, nseg)
    for k in 1:nseg
        th = 2.0 * Float64(pi) * Float64(k - 1) / Float64(nseg - 1)
        st, ct = sincos(th)
        rb[k] = R0_MAJOR + A_MINOR * ct
        zb[k] = A_MINOR * st
    end
    WasmMakie.lines!(ax, rb, zb; color = (:steelblue, 0.45), linewidth = 1.2)
    return nothing
end

function build_figure(
        vy_m6::Float64,
        vz_m6::Float64,
        r0_m::Float64,
        b_t::Float64,
        t_us::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::WasmMakie.Figure
    res = _trace_tokamak(vy_m6, vz_m6, r0_m, b_t, t_us)
    orb = res.orb

    fig = WasmMakie.Figure(; size = (920.0, 520.0), fontsize = 13)
    ax3 = WasmMakie.Axis3(
        fig[1, 1];
        title = "Tokamak Proton Orbit",
        xlabel = "x [m]",
        ylabel = "y [m]",
        zlabel = "z [m]",
        aspect = :data,
        azimuth = az_deg * (Float64(pi) / 180.0),
        elevation = el_deg * (Float64(pi) / 180.0),
        zoom_mult = zoom_pct / 100.0,
        perspectiveness = 0.25,
    )
    _add_torus_wireframe!(ax3)
    WasmMakie.lines!(ax3, orb.xs, orb.ys, orb.zs; color = :darkorange, linewidth = 1.6)

    ax2 = WasmMakie.Axis(
        fig[1, 2];
        title = "Poloidal Cross-Section",
        xlabel = "R [m]",
        ylabel = "z [m]",
        aspect = WasmMakie.DataAspect(),
    )
    _add_poloidal_boundary!(ax2)
    WasmMakie.lines!(ax2, res.rmaj, orb.zs; color = :darkorange, linewidth = 1.5)
    return fig
end

function render_tokamak_profile(
        vy_m6::Float64,
        vz_m6::Float64,
        r0_m::Float64,
        b_t::Float64,
        t_us::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::Nothing
    fig = build_figure(vy_m6, vz_m6, r0_m, b_t, t_us, az_deg, el_deg, zoom_pct)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    for (vy, vz, r0) in ((2.15, 3.1, 7.36), (1.15, 5.1, 6.65))
        res = _trace_tokamak(vy, vz, r0, 5.3, 40.0)
        @assert res.orb.rel_energy_err < 1.0e-9 "Tokamak energy err $(res.orb.rel_energy_err)"
        @assert all(isfinite, res.rmaj) && all(isfinite, res.orb.zs)
        fig = build_figure(vy, vz, r0, 5.3, 40.0, 225.0, 25.0, 100.0)
        rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
        WasmMakie.render!(fig, rec)
        @assert length(rec.commands) > 50
    end
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC,
        render_tokamak_profile,
        ntuple(_ -> Float64, 8),
        verify_native,
        out_dir;
        source_files = [String(@__FILE__)],
        force,
    )
end

end # module
