module WasmDemoCommon

using BorisPushers
using LinearAlgebra: norm
using SHA: sha256, bytes2hex
using StaticArrays: SVector, SA
using TestParticle
import WasmMakie

export CameraSpec, ControlSpec, PresetSpec, DemoSpec
export slider_spec, toggle_spec, spec_to_json
export boris_trace_samples, rk4_gc_trace_samples, static_field, dynamic_field
export write_shared_assets, build_demo!

struct CameraSpec
    az::Float64
    el::Float64
    zoom::Float64
end

struct ControlSpec
    id::String
    kind::String
    label::String
    unit::String
    min::Float64
    max::Float64
    step::Float64
    default::Float64
    decimals::Int
    group::String
end

function slider_spec(
        id::String,
        label::String,
        min::Real,
        max::Real,
        step::Real,
        default::Real;
        unit::String = "",
        decimals::Int = 0,
    )::ControlSpec
    return ControlSpec(
        id,
        "slider",
        label,
        unit,
        Float64(min),
        Float64(max),
        Float64(step),
        Float64(default),
        decimals,
        "",
    )
end

function toggle_spec(
        id::String,
        label::String,
        default::Bool;
        group::String = "",
    )::ControlSpec
    return ControlSpec(
        id,
        "toggle",
        label,
        "",
        0.0,
        1.0,
        1.0,
        default ? 1.0 : 0.0,
        0,
        group,
    )
end

struct PresetSpec
    id::String
    label::String
    values::Vector{Pair{String, Float64}}
end

struct DemoSpec
    name::String
    title::String
    export_name::String
    width::Int
    height::Int
    camera::Union{CameraSpec, Nothing}
    controls::Vector{ControlSpec}
    presets::Vector{PresetSpec}
end

function _json_escape(s::AbstractString)::String
    io = IOBuffer()
    write(io, '"')
    for ch in s
        if ch == '"'
            write(io, "\\\"")
        elseif ch == '\\'
            write(io, "\\\\")
        elseif ch == '\n'
            write(io, "\\n")
        elseif ch == '\r'
            write(io, "\\r")
        elseif ch == '\t'
            write(io, "\\t")
        else
            write(io, ch)
        end
    end
    write(io, '"')
    return String(take!(io))
end

function spec_to_json(spec::DemoSpec)::String
    io = IOBuffer()
    write(io, "{\n")
    write(io, "  \"name\": ", _json_escape(spec.name), ",\n")
    write(io, "  \"title\": ", _json_escape(spec.title), ",\n")
    write(io, "  \"exportName\": ", _json_escape(spec.export_name), ",\n")
    write(io, "  \"width\": ", string(spec.width), ",\n")
    write(io, "  \"height\": ", string(spec.height), ",\n")

    if spec.camera === nothing
        write(io, "  \"camera\": null,\n")
    else
        c = spec.camera
        write(
            io,
            "  \"camera\": {\"az\": ",
            string(c.az),
            ", \"el\": ",
            string(c.el),
            ", \"zoom\": ",
            string(c.zoom),
            "},\n",
        )
    end

    write(io, "  \"controls\": [\n")
    for (i, ctl) in enumerate(spec.controls)
        write(io, "    {")
        write(io, "\"id\": ", _json_escape(ctl.id), ", ")
        write(io, "\"kind\": ", _json_escape(ctl.kind), ", ")
        write(io, "\"label\": ", _json_escape(ctl.label), ", ")
        write(io, "\"unit\": ", _json_escape(ctl.unit), ", ")
        write(io, "\"min\": ", string(ctl.min), ", ")
        write(io, "\"max\": ", string(ctl.max), ", ")
        write(io, "\"step\": ", string(ctl.step), ", ")
        write(io, "\"default\": ", string(ctl.default), ", ")
        write(io, "\"decimals\": ", string(ctl.decimals), ", ")
        write(io, "\"group\": ", _json_escape(ctl.group))
        write(io, i < length(spec.controls) ? "},\n" : "}\n")
    end
    write(io, "  ],\n")

    write(io, "  \"presets\": [\n")
    for (i, pr) in enumerate(spec.presets)
        write(io, "    {\"id\": ", _json_escape(pr.id), ", ")
        write(io, "\"label\": ", _json_escape(pr.label), ", ")
        write(io, "\"values\": {")
        for (j, (k, v)) in enumerate(pr.values)
            write(io, _json_escape(k), ": ", string(v))
            j < length(pr.values) && write(io, ", ")
        end
        write(io, "}}")
        write(io, i < length(spec.presets) ? ",\n" : "\n")
    end
    write(io, "  ]\n")
    write(io, "}\n")
    return String(take!(io))
end

@inline static_field(f::F) where {F} = TestParticle.Field{false, F}(f)
@inline dynamic_field(f::F) where {F} = TestParticle.Field{true, F}(f)

@inline _never_stop(::SVector{3, Float64})::Bool = false

struct BorisSamples
    ts::Vector{Float64}
    xs::Vector{Float64}
    ys::Vector{Float64}
    zs::Vector{Float64}
    vxs::Vector{Float64}
    vys::Vector{Float64}
    vzs::Vector{Float64}
    rel_energy_err::Float64
    min_r::Float64
end

@inline function _solve_boris_wasm(
        prob, alg, dt::Float64, stride::Int64, stop_fn::F,
    ) where {F}
    if stop_fn === _never_stop
        return stride > Int64(1) ?
            solve(prob, alg; dt, saveat = Float64(stride) * abs(dt)) :
            solve(prob, alg; dt)
    end
    iso = (u, _, _) -> stop_fn(SA[u[1], u[2], u[3]])
    return stride > Int64(1) ?
        solve(prob, alg; dt, saveat = Float64(stride) * abs(dt), isoutside = iso) :
        solve(prob, alg; dt, isoutside = iso)
end

function boris_trace_samples(
        r0::SVector{3, Float64},
        v0::SVector{3, Float64},
        p,
        t_end::Float64,
        dt_raw::Float64;
        alg::BorisPushers.AbstractBoris = BorisPushers.MultistepBoris6(; n = 4),
        min_nt::Int64 = Int64(200),
        max_nt::Int64 = Int64(25_000),
        max_pts::Int64 = Int64(1500),
        stop_fn::F = _never_stop,
    )::BorisSamples where {F}
    nt = clamp(round(Int64, abs(t_end) / dt_raw), min_nt, max_nt)
    dt = t_end / Float64(nt)
    stride = max(Int64(1), cld(nt, max_pts - Int64(1)))

    u0 = SA[r0[1], r0[2], r0[3], v0[1], v0[2], v0[3]]
    prob = TraceProblem(u0, (0.0, t_end), p)
    sol = _solve_boris_wasm(prob, alg, dt, stride, stop_fn)

    ts = sol.t
    us = sol.u
    n = length(ts)
    xs = Vector{Float64}(undef, n)
    ys = Vector{Float64}(undef, n)
    zs = Vector{Float64}(undef, n)
    vxs = Vector{Float64}(undef, n)
    vys = Vector{Float64}(undef, n)
    vzs = Vector{Float64}(undef, n)

    min_r2 = r0[1]^2 + r0[2]^2 + r0[3]^2
    for i in 1:n
        ui = us[i]
        x, y, z = ui[1], ui[2], ui[3]
        xs[i] = x
        ys[i] = y
        zs[i] = z
        vxs[i] = ui[4]
        vys[i] = ui[5]
        vzs[i] = ui[6]
        r2 = muladd(x, x, muladd(y, y, z * z))
        r2 < min_r2 && (min_r2 = r2)
    end

    u_end = us[n]
    v0_2 = v0[1]^2 + v0[2]^2 + v0[3]^2
    v_end2 = u_end[4]^2 + u_end[5]^2 + u_end[6]^2
    rel_energy_err = v0_2 > 0.0 ? abs(v_end2 - v0_2) / v0_2 : 0.0

    return BorisSamples(ts, xs, ys, zs, vxs, vys, vzs, rel_energy_err, sqrt(min_r2))
end

struct GCSamples
    ts::Vector{Float64}
    xs::Vector{Float64}
    ys::Vector{Float64}
    zs::Vector{Float64}
    vpars::Vector{Float64}
    mus::Vector{Float64}
    rel_energy_err::Float64
    min_r::Float64
end

@inline function _gc_kinetic_energy(y::SVector{5, Float64}, p, t::Float64)::Float64
    b_mag = norm(p.B(SA[y[1], y[2], y[3]], t))
    return 0.5 * p.m * y[4] * y[4] + y[5] * b_mag
end

function rk4_gc_trace_samples(
        u0::SVector{6, Float64},
        p,
        t_end::Float64,
        dt_target::Float64;
        min_nt::Int64 = Int64(200),
        max_nt::Int64 = Int64(2000),
        max_pts::Int64 = Int64(1000),
        stop_fn::F = _never_stop,
    )::GCSamples where {F}
    y = TestParticle.full_to_gc(u0, p)

    nt = clamp(round(Int64, abs(t_end) / dt_target), min_nt, max_nt)
    dt = t_end / Float64(nt)
    stride = max(Int64(1), cld(nt, max_pts - Int64(1)))
    nsample_est = fld(nt, stride) + Int64(2)

    ts = Float64[]
    xs = Float64[]
    ys = Float64[]
    zs = Float64[]
    vpars = Float64[]
    mus = Float64[]
    sizehint!(ts, nsample_est)
    sizehint!(xs, nsample_est)
    sizehint!(ys, nsample_est)
    sizehint!(zs, nsample_est)
    sizehint!(vpars, nsample_est)
    sizehint!(mus, nsample_est)

    push!(ts, 0.0)
    push!(xs, y[1])
    push!(ys, y[2])
    push!(zs, y[3])
    push!(vpars, y[4])
    push!(mus, y[5])

    e0 = _gc_kinetic_energy(y, p, 0.0)
    min_r2 = y[1]^2 + y[2]^2 + y[3]^2
    t_last = t_end

    it = Int64(1)
    while it <= nt
        t = Float64(it - Int64(1)) * dt
        k1 = TestParticle.trace_gc(y, p, t)
        k2 = TestParticle.trace_gc(y + 0.5 * dt * k1, p, t + 0.5 * dt)
        k3 = TestParticle.trace_gc(y + 0.5 * dt * k2, p, t + 0.5 * dt)
        k4 = TestParticle.trace_gc(y + dt * k3, p, t + dt)
        y = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

        r2 = muladd(y[1], y[1], muladd(y[2], y[2], y[3] * y[3]))
        r2 < min_r2 && (min_r2 = r2)
        t_cur = Float64(it) * dt
        stopped = stop_fn(SA[y[1], y[2], y[3]])
        if stopped || rem(it, stride) == Int64(0) || it == nt
            push!(ts, t_cur)
            push!(xs, y[1])
            push!(ys, y[2])
            push!(zs, y[3])
            push!(vpars, y[4])
            push!(mus, y[5])
        end
        if stopped
            t_last = t_cur
            break
        end
        it += Int64(1)
    end

    e_end = _gc_kinetic_energy(y, p, t_last)
    rel_energy_err = e0 > 0.0 ? abs(e_end - e0) / e0 : 0.0

    return GCSamples(ts, xs, ys, zs, vpars, mus, rel_energy_err, sqrt(min_r2))
end

function _wrap_es_module(glue::String)::String
    return glue * """

        export {
          canvas2d_imports,
          canvas2d_setup_hidpi,
          canvas2d_create_back_buffer,
          canvas2d_present_frame,
          canvas2d_frame_presenter,
          canvas2d_fonts_ready,
          canvas2d_load_fonts,
        };
        """
end

function _files_sha256(paths::Vector{String}; extra::String = "")::String
    ctx_buf = IOBuffer()
    write(ctx_buf, extra)
    for path in sort(paths)
        write(ctx_buf, path)
        write(ctx_buf, read(path))
    end
    return bytes2hex(sha256(take!(ctx_buf)))
end

function write_shared_assets(out_dir::AbstractString; force::Bool = false)::Nothing
    mkpath(out_dir)
    glue_path = joinpath(out_dir, "wasmmakie-glue.js")
    fonts_path = joinpath(out_dir, "wasmmakie-fonts.json")
    hash_path = joinpath(out_dir, "shared.sha256")

    ver_str = string(Base.pkgversion(WasmMakie))
    current_hash = _files_sha256([@__FILE__]; extra = ver_str)
    is_cached = !force &&
        isfile(glue_path) &&
        isfile(fonts_path) &&
        isfile(hash_path) &&
        read(hash_path, String) == current_hash

    is_cached && return nothing

    write(glue_path, _wrap_es_module(WasmMakie.js_glue()))
    write(fonts_path, WasmMakie.font_faces_json())
    write(hash_path, current_hash)
    return nothing
end

function build_demo!(
        spec::DemoSpec,
        @nospecialize(render_fn),
        argtypes::Tuple,
        @nospecialize(verify_fn),
        out_dir::AbstractString;
        source_files::Vector{String},
        force::Bool = false,
    )::String
    mkpath(out_dir)
    wasm_path = joinpath(out_dir, "$(spec.name).wasm")
    meta_path = joinpath(out_dir, "$(spec.name).meta.json")
    hash_path = joinpath(out_dir, "$(spec.name).sha256")

    all_sources = unique(vcat([@__FILE__], source_files))
    ver_str = string(Base.pkgversion(WasmMakie))
    current_hash = _files_sha256(all_sources; extra = ver_str * spec_to_json(spec))

    is_cached = !force &&
        isfile(wasm_path) &&
        isfile(meta_path) &&
        isfile(hash_path) &&
        read(hash_path, String) == current_hash

    if is_cached
        @info "WasmDemos[$(spec.name)]: using cached WasmGC module"
        return wasm_path
    end

    @info "WasmDemos[$(spec.name)]: verifying native physics & layout..."
    verify_fn()

    @info "WasmDemos[$(spec.name)]: compiling $(spec.export_name) to WasmGC..."
    t_compile = @elapsed wasm_bytes = WasmMakie.compile_figure(
        render_fn,
        argtypes;
        optimize = true,
        opt_level = :Os,
    )
    @info "WasmDemos[$(spec.name)]: compiled $(round(length(wasm_bytes) / 1024; digits = 1)) KiB in $(round(t_compile; digits = 2)) s"

    write(wasm_path, wasm_bytes)
    write(meta_path, spec_to_json(spec))
    write(hash_path, current_hash)
    return wasm_path
end

end # module
