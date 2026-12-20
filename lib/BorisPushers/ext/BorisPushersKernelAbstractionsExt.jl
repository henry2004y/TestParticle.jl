module BorisPushersKernelAbstractionsExt

using BorisPushers
import BorisPushers: AbstractBoris, PerParticleParams,
    advance_boris, update_velocity_half, update_velocity_node,
    use_saveat, saveat_reached, saveat_interpolate,
    _particle_params, _wrap_props, _speed_of_light, _is_zero_force,
    _has_isoutside, _is_on_backend, _should_pin, _pin_array!, _staging_array,
    _copy_matrix_to_host, _copy_to_host, _copy_column!,
    _freeze_trailing!, _terminated_flags,
    _unpack_endpoint_solutions!, _unpack_dense_solutions!,
    _trace_boris_unchecked, ODE_DEFAULT_ISOUTOFDOMAIN,
    adapt_field_to_gpu, _adapt_E_to_gpu, adapt_params

using KernelAbstractions: @kernel, @index, @Const, synchronize, Backend, CPU
import KernelAbstractions as KA
import Adapt
using SciMLBase: AbstractODEProblem, BasicEnsembleAlgorithm, EnsembleProblem
import SciMLBase
using StaticArrays: SVector

@inline function _sync(backend::B) where {B <: Backend}
    nameof(B) === :JLBackend && return nothing
    return synchronize(backend)
end

@inline BorisPushers._is_cpu_backend(::CPU) = true
@inline BorisPushers._ka_get_backend(a::AbstractArray) = KA.get_backend(a)
@inline BorisPushers._ka_is_on_backend(a::AbstractArray, backend::Backend) =
    KA.get_backend(a) == backend
@inline function BorisPushers._alloc_device_zeros(
        backend::Backend, ::Type{T}, m::Int, n::Int
    ) where {T}
    return KA.zeros(backend, T, m, n)
end

function BorisPushers._pin_device_array!(backend::Backend, a::AbstractArray)
    backend isa CPU && return a
    if isdefined(KA, :pagelock!)
        try
            KA.pagelock!(backend, a) === nothing && return a
        catch
        end
    end
    m = parentmodule(typeof(backend))
    while true
        if isdefined(m, :pin)
            try
                m.pin(a)
                return a
            catch
            end
        elseif isdefined(m, :Mem) && isdefined(getfield(m, :Mem), :pin)
            try
                getfield(m, :Mem).pin(a)
                return a
            catch
            end
        end
        parent = parentmodule(m)
        (parent === m || parent === Main || parent === Base || parent === Core) && break
        m = parent
    end
    for pkg in (:CUDA, :AMDGPU, :Metal, :oneAPI)
        if isdefined(Main, pkg)
            mod = getfield(Main, pkg)
            if isdefined(mod, :pin)
                try
                    mod.pin(a)
                    return a
                catch
                end
            elseif isdefined(mod, :Mem) && isdefined(getfield(mod, :Mem), :pin)
                try
                    getfield(mod, :Mem).pin(a)
                    return a
                catch
                end
            end
        end
    end
    return a
end

# --- Field and Parameter Adaptation ---

BorisPushers.adapt_field_to_gpu(field, ::CPU) = field
BorisPushers.adapt_field_to_gpu(field, backend::Backend) = Adapt.adapt(backend, field)
BorisPushers.adapt_field_to_gpu(field::Function, ::CPU) = field

BorisPushers.adapt_params(p, ::CPU) = p
BorisPushers.adapt_params(pp::PerParticleParams, ::CPU) = pp

function BorisPushers.adapt_params(pp::PerParticleParams, backend::Backend)
    base_gpu = adapt_params(pp.base, backend)
    props_gpu = _is_on_backend(pp.props, backend) ? pp.props :
        Adapt.adapt(backend, pp.props)
    return PerParticleParams(base_gpu, props_gpu)
end

function BorisPushers.adapt_params(p, backend::Backend)
    B = adapt_field_to_gpu(p.B, backend)
    E = _adapt_E_to_gpu(p.E, backend, p.B, B)
    q2m = p.q2m
    c = _speed_of_light(p)
    has_F = hasproperty(p, :F) && !_is_zero_force(p.F)
    if has_F
        F = adapt_field_to_gpu(p.F, backend)
        m = p.m
        return c === nothing ? (; q2m, m, E, B, F) : (; q2m, m, E, B, F, c)
    end
    return c === nothing ? (; q2m, E, B) : (; q2m, E, B, c)
end

# --- Device Kernels ---

@kernel function boris_trajectory_kernel!(
        xv, p, @Const(dt), @Const(t0), @Const(nt), @Const(offset), @Const(alg)
    )
    idx = @index(Global)
    i = idx + offset
    @inbounds begin
        r = SVector(xv[i, 1], xv[i, 2], xv[i, 3])
        v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
    end

    p_i = _particle_params(p, i)
    v_half = update_velocity_half(v, r, dt, t0, p_i, alg)

    for it in 1:nt
        t = t0 + (it - 1) * dt
        r, v_half = advance_boris(v_half, r, dt, t, p_i, alg)
    end

    t_end = t0 + nt * dt
    v_end = update_velocity_node(v_half, r, dt, t_end, p_i, alg)

    @inbounds begin
        xv[i, 1] = r[1]
        xv[i, 2] = r[2]
        xv[i, 3] = r[3]
        xv[i, 4] = v_end[1]
        xv[i, 5] = v_end[2]
        xv[i, 6] = v_end[3]
    end
end

@kernel function boris_trajectory_checked_kernel!(
        xv, p, @Const(dt), @Const(t0), @Const(nt), @Const(offset), @Const(alg),
        @Const(isoutside), status
    )
    idx = @index(Global)
    i = idx + offset
    @inbounds begin
        r = SVector(xv[i, 1], xv[i, 2], xv[i, 3])
        v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
    end

    p_i = _particle_params(p, i)
    v_half = update_velocity_half(v, r, dt, t0, p_i, alg)

    t = t0
    rejected = 0

    for it in 1:nt
        t = t0 + (it - 1) * dt
        r_new, v_half_new = advance_boris(v_half, r, dt, t, p_i, alg)

        t_current = t0 + it * dt
        v_node = update_velocity_node(v_half_new, r_new, dt, t_current, p_i, alg)
        if isoutside(vcat(r_new, v_node), p_i, t_current)
            rejected = it
            break
        end

        r, v_half = r_new, v_half_new
    end

    if rejected > 0
        @inbounds status[i] = rejected
    end

    t_end = rejected > 0 ? t : (t0 + nt * dt)
    v_end = update_velocity_node(v_half, r, dt, t_end, p_i, alg)

    @inbounds begin
        xv[i, 1] = r[1]
        xv[i, 2] = r[2]
        xv[i, 3] = r[3]
        xv[i, 4] = v_end[1]
        xv[i, 5] = v_end[2]
        xv[i, 6] = v_end[3]
    end
end

@kernel function boris_saveat_kernel!(
        saved_data, @Const(xv), @Const(plan_times), p, @Const(dt),
        @Const(t0), @Const(nt), @Const(nsave), @Const(dir),
        @Const(save_start), @Const(save_end), @Const(offset), @Const(alg)
    )
    idx = @index(Global)
    i = idx + offset
    @inbounds begin
        r = SVector(xv[i, 1], xv[i, 2], xv[i, 3])
        v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
    end

    iout = 0
    if save_start
        iout += 1
        @inbounds begin
            saved_data[i, 1, iout] = r[1]
            saved_data[i, 2, iout] = r[2]
            saved_data[i, 3, iout] = r[3]
            saved_data[i, 4, iout] = v[1]
            saved_data[i, 5, iout] = v[2]
            saved_data[i, 6, iout] = v[3]
        end
    end

    p_i = _particle_params(p, i)
    v_half = update_velocity_half(v, r, dt, t0, p_i, alg)
    isave = 1
    r_prev = r
    v_half_prev = v_half
    t_prev = t0

    for it in 1:nt
        t_current = t0 + it * dt
        r, v_half = advance_boris(v_half_prev, r_prev, dt, t_prev, p_i, alg)

        if isave <= nsave && @inbounds saveat_reached(plan_times[isave], t_current, dir)
            v_prev = update_velocity_node(v_half_prev, r_prev, dt, t_prev, p_i, alg)
            v_cur = update_velocity_node(v_half, r, dt, t_current, p_i, alg)

            y_prev = SVector(
                r_prev[1], r_prev[2], r_prev[3],
                v_prev[1], v_prev[2], v_prev[3]
            )
            y_cur = SVector(
                r[1], r[2], r[3],
                v_cur[1], v_cur[2], v_cur[3]
            )

            while isave <= nsave &&
                    @inbounds saveat_reached(plan_times[isave], t_current, dir)
                t_target = @inbounds plan_times[isave]
                y_target = saveat_interpolate(t_prev, y_prev, t_current, y_cur, t_target)
                iout += 1
                @inbounds begin
                    saved_data[i, 1, iout] = y_target[1]
                    saved_data[i, 2, iout] = y_target[2]
                    saved_data[i, 3, iout] = y_target[3]
                    saved_data[i, 4, iout] = y_target[4]
                    saved_data[i, 5, iout] = y_target[5]
                    saved_data[i, 6, iout] = y_target[6]
                end
                isave += 1
            end
        end

        r_prev = r
        v_half_prev = v_half
        t_prev = t_current
    end

    if save_end
        t_end = t0 + nt * dt
        v_end = update_velocity_node(v_half, r, dt, t_end, p_i, alg)
        iout += 1
        @inbounds begin
            saved_data[i, 1, iout] = r[1]
            saved_data[i, 2, iout] = r[2]
            saved_data[i, 3, iout] = r[3]
            saved_data[i, 4, iout] = v_end[1]
            saved_data[i, 5, iout] = v_end[2]
            saved_data[i, 6, iout] = v_end[3]
        end
    end
end

@kernel function boris_saveat_checked_kernel!(
        saved_data, @Const(xv), @Const(plan_times), p, @Const(dt),
        @Const(t0), @Const(nt), @Const(nsave), @Const(dir),
        @Const(save_start), @Const(save_end), @Const(offset), @Const(alg),
        @Const(isoutside), status, nout_out
    )
    idx = @index(Global)
    i = idx + offset
    @inbounds begin
        r = SVector(xv[i, 1], xv[i, 2], xv[i, 3])
        v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
    end

    iout = 0
    if save_start
        iout += 1
        @inbounds begin
            saved_data[i, 1, iout] = r[1]
            saved_data[i, 2, iout] = r[2]
            saved_data[i, 3, iout] = r[3]
            saved_data[i, 4, iout] = v[1]
            saved_data[i, 5, iout] = v[2]
            saved_data[i, 6, iout] = v[3]
        end
    end

    p_i = _particle_params(p, i)
    v_half = update_velocity_half(v, r, dt, t0, p_i, alg)
    isave = 1
    r_prev = r
    v_half_prev = v_half
    t_prev = t0

    t_out_last = t0
    has_out = save_start
    rejected = 0

    for it in 1:nt
        t_current = t0 + it * dt
        r, v_half = advance_boris(v_half_prev, r_prev, dt, t_prev, p_i, alg)

        v_node = update_velocity_node(v_half, r, dt, t_current, p_i, alg)
        if isoutside(vcat(r, v_node), p_i, t_current)
            r, v_half = r_prev, v_half_prev
            rejected = it
            break
        end

        if isave <= nsave && @inbounds saveat_reached(plan_times[isave], t_current, dir)
            v_prev = update_velocity_node(v_half_prev, r_prev, dt, t_prev, p_i, alg)
            v_cur = update_velocity_node(v_half, r, dt, t_current, p_i, alg)

            y_prev = SVector(
                r_prev[1], r_prev[2], r_prev[3],
                v_prev[1], v_prev[2], v_prev[3]
            )
            y_cur = SVector(
                r[1], r[2], r[3],
                v_cur[1], v_cur[2], v_cur[3]
            )

            while isave <= nsave &&
                    @inbounds saveat_reached(plan_times[isave], t_current, dir)
                t_target = @inbounds plan_times[isave]
                y_target = saveat_interpolate(t_prev, y_prev, t_current, y_cur, t_target)
                iout += 1
                @inbounds begin
                    saved_data[i, 1, iout] = y_target[1]
                    saved_data[i, 2, iout] = y_target[2]
                    saved_data[i, 3, iout] = y_target[3]
                    saved_data[i, 4, iout] = y_target[4]
                    saved_data[i, 5, iout] = y_target[5]
                    saved_data[i, 6, iout] = y_target[6]
                end
                t_out_last = t_target
                has_out = true
                isave += 1
            end
        end

        r_prev = r
        v_half_prev = v_half
        t_prev = t_current
    end

    t_end = rejected > 0 ? t_prev : (t0 + nt * dt)

    if save_end && (rejected == 0 || !has_out || dir * (t_end - t_out_last) > 0)
        v_end = update_velocity_node(v_half, r, dt, t_end, p_i, alg)
        iout += 1
        @inbounds begin
            saved_data[i, 1, iout] = r[1]
            saved_data[i, 2, iout] = r[2]
            saved_data[i, 3, iout] = r[3]
            saved_data[i, 4, iout] = v_end[1]
            saved_data[i, 5, iout] = v_end[2]
            saved_data[i, 6, iout] = v_end[3]
        end
    end

    if rejected > 0
        @inbounds status[i] = rejected
        @inbounds nout_out[i] = iout
    end
end

@kernel function boris_everystep_kernel!(
        saved_data, @Const(xv), p, @Const(dt),
        @Const(t0), @Const(nt), @Const(save_start), @Const(save_end),
        @Const(offset), @Const(alg)
    )
    idx = @index(Global)
    i = idx + offset
    @inbounds begin
        r = SVector(xv[i, 1], xv[i, 2], xv[i, 3])
        v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
    end

    iout = 0
    if save_start
        iout += 1
        @inbounds begin
            saved_data[i, 1, iout] = r[1]
            saved_data[i, 2, iout] = r[2]
            saved_data[i, 3, iout] = r[3]
            saved_data[i, 4, iout] = v[1]
            saved_data[i, 5, iout] = v[2]
            saved_data[i, 6, iout] = v[3]
        end
    end

    p_i = _particle_params(p, i)
    v_half = update_velocity_half(v, r, dt, t0, p_i, alg)

    for it in 1:nt
        t_prev = t0 + (it - 1) * dt
        r, v_half = advance_boris(v_half, r, dt, t_prev, p_i, alg)
        t_current = t0 + it * dt

        if it < nt || save_end
            v_node = update_velocity_node(v_half, r, dt, t_current, p_i, alg)
            iout += 1
            @inbounds begin
                saved_data[i, 1, iout] = r[1]
                saved_data[i, 2, iout] = r[2]
                saved_data[i, 3, iout] = r[3]
                saved_data[i, 4, iout] = v_node[1]
                saved_data[i, 5, iout] = v_node[2]
                saved_data[i, 6, iout] = v_node[3]
            end
        end
    end
end

@kernel function boris_everystep_checked_kernel!(
        saved_data, @Const(xv), p, @Const(dt),
        @Const(t0), @Const(nt), @Const(save_start), @Const(save_end),
        @Const(offset), @Const(alg),
        @Const(isoutside), status, nout_out
    )
    idx = @index(Global)
    i = idx + offset
    @inbounds begin
        r = SVector(xv[i, 1], xv[i, 2], xv[i, 3])
        v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
    end

    iout = 0
    if save_start
        iout += 1
        @inbounds begin
            saved_data[i, 1, iout] = r[1]
            saved_data[i, 2, iout] = r[2]
            saved_data[i, 3, iout] = r[3]
            saved_data[i, 4, iout] = v[1]
            saved_data[i, 5, iout] = v[2]
            saved_data[i, 6, iout] = v[3]
        end
    end

    p_i = _particle_params(p, i)
    v_half = update_velocity_half(v, r, dt, t0, p_i, alg)
    rejected = 0

    for it in 1:nt
        t_prev = t0 + (it - 1) * dt
        r_prev = r
        v_half_prev = v_half
        r, v_half = advance_boris(v_half, r, dt, t_prev, p_i, alg)
        t_current = t0 + it * dt

        v_node = update_velocity_node(v_half, r, dt, t_current, p_i, alg)
        if isoutside(vcat(r, v_node), p_i, t_current)
            r, v_half = r_prev, v_half_prev
            rejected = it
            break
        end

        if it < nt || save_end
            iout += 1
            @inbounds begin
                saved_data[i, 1, iout] = r[1]
                saved_data[i, 2, iout] = r[2]
                saved_data[i, 3, iout] = r[3]
                saved_data[i, 4, iout] = v_node[1]
                saved_data[i, 5, iout] = v_node[2]
                saved_data[i, 6, iout] = v_node[3]
            end
        end
    end

    if rejected > 0
        @inbounds status[i] = rejected
        @inbounds nout_out[i] = iout
    end
end

@kernel function _freeze_trailing_kernel!(
        u, @Const(status), @Const(nout_out), @Const(nout)
    )
    i = @index(Global)
    @inbounds begin
        k = status[i]
        if k > 0
            emitted = nout_out[i]
            if emitted > 0 && emitted < nout
                for j in (emitted + 1):nout, c in 1:6
                    u[i, c, j] = u[i, c, emitted]
                end
            end
        end
    end
end

@kernel function _copy_slice_kernel!(u, @Const(src), @Const(offset), @Const(slot))
    idx = @index(Global)
    i = idx + offset
    @inbounds for c in 1:6
        u[i, c, slot] = src[i, c]
    end
end

@kernel function _terminated_flags_kernel!(flags, @Const(status))
    i = @index(Global)
    @inbounds flags[i] = status[i] > 0
end

@kernel function _trace_boris_kernel!(
        xv_out, xv_in, p, @Const(dt), @Const(t0), @Const(nt), @Const(alg)
    )
    i = @index(Global)
    @inbounds begin
        r0 = SVector(xv_in[i, 1], xv_in[i, 2], xv_in[i, 3])
        v0 = SVector(xv_in[i, 4], xv_in[i, 5], xv_in[i, 6])
    end
    p_i = _particle_params(p, i)
    r, v = _trace_boris_unchecked(r0, v0, p_i, dt, t0, nt, alg)
    @inbounds begin
        xv_out[i, 1] = r[1]
        xv_out[i, 2] = r[2]
        xv_out[i, 3] = r[3]
        xv_out[i, 4] = v[1]
        xv_out[i, 5] = v[2]
        xv_out[i, 6] = v[3]
    end
end

# --- Device Drivers ---

function BorisPushers._trace_boris_device!(
        xv_out, xv_in, p, dt, t0, nt, alg, props, backend::Backend, workgroup_size::Int
    )
    n = size(xv_in, 1)
    props_dev = if props === nothing
        nothing
    elseif _is_on_backend(props, backend)
        props
    else
        Adapt.adapt(backend, props)
    end
    p_dev = adapt_params(_wrap_props(p, props_dev), backend)
    kernel! = _trace_boris_kernel!(backend, workgroup_size)
    kernel!(xv_out, xv_in, p_dev, dt, t0, nt, alg; ndrange = n)
    _sync(backend)
    return xv_out
end

function BorisPushers._solve_device_raw!(
        ::Val{DeviceOut}, backend::Backend, xv_current, xv_init, irange;
        dt, tspan, plan, workgroup_size, p_gpu, p_host, alg, nout, nt,
        save_start, save_end, save_everystep, prob, pin::Bool,
        isoutside::F, saved_times
    ) where {DeviceOut, F}
    T = eltype(xv_current)
    n_total = size(xv_current, 1)
    offset = irange.start - 1
    n_particles = length(irange)
    check = _has_isoutside(isoutside)
    isoutside_gpu = check ? adapt_field_to_gpu(isoutside, backend) : nothing
    dense = use_saveat(plan) || save_everystep
    alias = !dense && !save_start && nout == 1

    if !dense
        u_dev = DeviceOut && !alias ? KA.zeros(backend, T, n_total, 6, nout) : nothing
        if u_dev !== nothing && save_start && n_particles > 0
            ckernel! = _copy_slice_kernel!(backend, workgroup_size)
            ckernel!(u_dev, xv_current, offset, 1; ndrange = n_particles)
            _sync(backend)
        end
        if check
            status = KA.zeros(backend, Int, n_particles)
            kernel! = boris_trajectory_checked_kernel!(backend, workgroup_size)
            kernel!(
                xv_current, p_gpu, dt, tspan[1], nt, offset, alg,
                isoutside_gpu, status; ndrange = n_particles
            )
        else
            status = nothing
            kernel! = boris_trajectory_kernel!(backend, workgroup_size)
            kernel!(
                xv_current, p_gpu, dt, tspan[1], nt, offset, alg;
                ndrange = n_particles
            )
        end
        _sync(backend)

        if DeviceOut
            terminated_dev = if check
                flags = KA.zeros(backend, Bool, n_total)
                fkernel! = _terminated_flags_kernel!(backend, workgroup_size)
                fkernel!(flags, status; ndrange = n_particles)
                _sync(backend)
                flags
            else
                KA.zeros(backend, Bool, n_total)
            end
            if alias
                return (;
                    u = reshape(xv_current, n_total, 6, 1),
                    t = saved_times,
                    terminated = terminated_dev,
                )
            end
            if save_end && n_particles > 0
                ckernel! = _copy_slice_kernel!(backend, workgroup_size)
                ckernel!(u_dev, xv_current, offset, nout; ndrange = n_particles)
                _sync(backend)
            end
            return (; u = u_dev, t = saved_times, terminated = terminated_dev)
        end

        xv_host = _staging_array(backend, T, (n_total, 6); pin)
        copyto!(xv_host, xv_current)
        status_host = _copy_to_host(status, n_particles)
        if alias
            return (;
                u = reshape(xv_host, n_total, 6, 1), t = saved_times,
                terminated = _terminated_flags(status_host, n_total),
            )
        end
        xv_init_host = xv_init isa Array ? xv_init : _copy_matrix_to_host(xv_init)
        u = _staging_array(backend, T, (n_total, 6, nout); pin)
        save_start && _copy_column!(u, xv_init_host, irange, 1)
        save_end && _copy_column!(u, xv_host, irange, nout)
        return (;
            u, t = saved_times, terminated = _terminated_flags(status_host, n_total),
        )
    end

    saved_gpu = KA.zeros(backend, T, n_total, 6, nout)
    if check
        status = KA.zeros(backend, Int, n_particles)
        nout_out = KA.zeros(backend, Int, n_particles)
        if use_saveat(plan)
            plan_times_gpu = adapt_field_to_gpu(plan.times, backend)
            nsave = length(plan.times)
            kernel! = boris_saveat_checked_kernel!(backend, workgroup_size)
            kernel!(
                saved_gpu, xv_current, plan_times_gpu, p_gpu, dt,
                tspan[1], nt, nsave, plan.dir, save_start, save_end,
                offset, alg, isoutside_gpu, status, nout_out;
                ndrange = n_particles
            )
        else
            kernel! = boris_everystep_checked_kernel!(backend, workgroup_size)
            kernel!(
                saved_gpu, xv_current, p_gpu, dt,
                tspan[1], nt, save_start, save_end,
                offset, alg, isoutside_gpu, status, nout_out;
                ndrange = n_particles
            )
        end
    else
        status = nothing
        nout_out = nothing
        if use_saveat(plan)
            plan_times_gpu = adapt_field_to_gpu(plan.times, backend)
            nsave = length(plan.times)
            kernel! = boris_saveat_kernel!(backend, workgroup_size)
            kernel!(
                saved_gpu, xv_current, plan_times_gpu, p_gpu, dt,
                tspan[1], nt, nsave, plan.dir, save_start, save_end,
                offset, alg; ndrange = n_particles
            )
        else
            kernel! = boris_everystep_kernel!(backend, workgroup_size)
            kernel!(
                saved_gpu, xv_current, p_gpu, dt,
                tspan[1], nt, save_start, save_end,
                offset, alg; ndrange = n_particles
            )
        end
    end
    _sync(backend)

    if DeviceOut
        terminated_dev = if check
            fkernel! = _freeze_trailing_kernel!(backend, workgroup_size)
            fkernel!(saved_gpu, status, nout_out, nout; ndrange = n_total)
            flags = KA.zeros(backend, Bool, n_total)
            tkernel! = _terminated_flags_kernel!(backend, workgroup_size)
            tkernel!(flags, status; ndrange = n_particles)
            _sync(backend)
            flags
        else
            KA.zeros(backend, Bool, n_total)
        end
        return (; u = saved_gpu, t = saved_times, terminated = terminated_dev)
    end

    u = _staging_array(backend, T, (n_total, 6, nout); pin)
    copyto!(u, saved_gpu)

    status_host = _copy_to_host(status, n_particles)
    nout_out_host = _copy_to_host(nout_out, n_particles)
    _freeze_trailing!(u, status_host, nout_out_host, nout)

    return (; u, t = saved_times, terminated = _terminated_flags(status_host, n_total))
end

function BorisPushers._solve_device_serial(
        prob, backend::Backend, irange;
        dt, tspan, plan, save_start::Bool, save_end::Bool, save_everystep::Bool,
        workgroup_size::Int, xv_current, xv_init, is_cpu_accessible::Bool,
        p_gpu, p_host, alg, nout::Int, nt::Int,
        pin::Bool, isoutside::F, saved_times, sols
    ) where {F}
    T = eltype(xv_current)
    n_particles = length(irange)
    offset = irange.start - 1
    check = _has_isoutside(isoutside)
    isoutside_gpu = check ? adapt_field_to_gpu(isoutside, backend) : nothing

    if !use_saveat(plan) && !save_everystep
        if check
            status = KA.zeros(backend, Int, n_particles)
            traj_kernel! = boris_trajectory_checked_kernel!(backend, workgroup_size)
            traj_kernel!(
                xv_current, p_gpu, dt, tspan[1], nt, offset, alg,
                isoutside_gpu, status; ndrange = n_particles
            )
        else
            status = nothing
            traj_kernel! = boris_trajectory_kernel!(backend, workgroup_size)
            traj_kernel!(
                xv_current, p_gpu, dt, tspan[1], nt, offset, alg;
                ndrange = n_particles
            )
        end
        _sync(backend)

        xv_cpu_end = is_cpu_accessible ? xv_current : zeros(T, size(xv_current, 1), 6)
        if !is_cpu_accessible
            copyto!(xv_cpu_end, xv_current)
        end

        xv_init_host = xv_init isa Array ? xv_init : _copy_matrix_to_host(xv_init)
        _unpack_endpoint_solutions!(
            sols, irange, xv_init_host, xv_cpu_end, saved_times, nout, save_start,
            save_end, prob, p_host, alg, T;
            status = _copy_to_host(status, n_particles),
            t0 = tspan[1], dt
        )
    else
        n_total = size(xv_current, 1)
        saved_data_gpu = KA.zeros(backend, T, n_total, 6, nout)

        if check
            status = KA.zeros(backend, Int, n_particles)
            nout_out = KA.zeros(backend, Int, n_particles)
            if use_saveat(plan)
                plan_times_gpu = adapt_field_to_gpu(plan.times, backend)
                nsave = length(plan.times)
                kernel! = boris_saveat_checked_kernel!(backend, workgroup_size)
                kernel!(
                    saved_data_gpu, xv_current, plan_times_gpu, p_gpu, dt,
                    tspan[1], nt, nsave, plan.dir, save_start, save_end,
                    offset, alg, isoutside_gpu, status, nout_out;
                    ndrange = n_particles
                )
            else
                kernel! = boris_everystep_checked_kernel!(backend, workgroup_size)
                kernel!(
                    saved_data_gpu, xv_current, p_gpu, dt,
                    tspan[1], nt, save_start, save_end,
                    offset, alg, isoutside_gpu, status, nout_out;
                    ndrange = n_particles
                )
            end
        else
            status = nothing
            nout_out = nothing
            if use_saveat(plan)
                plan_times_gpu = adapt_field_to_gpu(plan.times, backend)
                nsave = length(plan.times)
                kernel! = boris_saveat_kernel!(backend, workgroup_size)
                kernel!(
                    saved_data_gpu, xv_current, plan_times_gpu, p_gpu, dt,
                    tspan[1], nt, nsave, plan.dir, save_start, save_end,
                    offset, alg; ndrange = n_particles
                )
            else
                kernel! = boris_everystep_kernel!(backend, workgroup_size)
                kernel!(
                    saved_data_gpu, xv_current, p_gpu, dt,
                    tspan[1], nt, save_start, save_end,
                    offset, alg; ndrange = n_particles
                )
            end
        end
        _sync(backend)

        saved_data_buf = if is_cpu_accessible
            saved_data_gpu
        else
            saved_cpu = _staging_array(backend, T, (n_total, 6, nout); pin)
            copyto!(saved_cpu, saved_data_gpu)
            saved_cpu
        end

        _unpack_dense_solutions!(
            sols, irange, saved_data_buf, saved_times, nout, prob, p_host, alg, T;
            status = _copy_to_host(status, n_particles),
            nout_out = _copy_to_host(nout_out, n_particles),
            t0 = tspan[1], dt, save_end
        )
    end

    return sols
end

# Backward compatibility overloads for passing KA Backend directly to solve
function SciMLBase.solve(
        prob::AbstractODEProblem,
        alg::AbstractBoris, backend::Backend;
        workgroup_size::Int = 256, pin::Union{Nothing, Bool} = nothing, kwargs...
    )
    return SciMLBase.solve(
        prob, alg, EnsembleKernel(backend; workgroup_size, pin); kwargs...
    )
end

function SciMLBase.solve(
        prob::SciMLBase.EnsembleProblem,
        alg::AbstractBoris, backend::Backend;
        workgroup_size::Int = 256, pin::Union{Nothing, Bool} = nothing, kwargs...
    )
    return SciMLBase.solve(
        prob, alg, EnsembleKernel(backend; workgroup_size, pin); kwargs...
    )
end

function SciMLBase.solve(
        prob::AbstractODEProblem,
        alg::AbstractBoris, backend::Backend, ::BasicEnsembleAlgorithm;
        workgroup_size::Int = 256, pin::Union{Nothing, Bool} = nothing, kwargs...
    )
    return SciMLBase.solve(
        prob, alg, EnsembleKernel(backend; workgroup_size, pin); kwargs...
    )
end

function SciMLBase.solve(
        prob::SciMLBase.EnsembleProblem,
        alg::AbstractBoris, backend::Backend, ::BasicEnsembleAlgorithm;
        workgroup_size::Int = 256, pin::Union{Nothing, Bool} = nothing, kwargs...
    )
    return SciMLBase.solve(
        prob, alg, EnsembleKernel(backend; workgroup_size, pin); kwargs...
    )
end

end # module BorisPushersKernelAbstractionsExt
