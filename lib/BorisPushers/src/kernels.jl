@inline function _sync(backend::B) where {B <: Backend}
    nameof(B) === :JLBackend && return nothing
    return synchronize(backend)
end

# GPU Boris kernels using KernelAbstractions.jl

"""
    adapt_field_to_gpu(field, backend::Backend)

Adapt interpolation fields or parameters to GPU memory using Adapt.jl.
Analytic functions and CPU backend return the input unchanged.
"""
adapt_field_to_gpu(field, ::CPU) = field
adapt_field_to_gpu(field, backend::Backend) = Adapt.adapt(backend, field)
# Disambiguates the CPU case from the `(::Function, ::Backend)` methods host
# packages add to this generic, so a boundary check can be adapted like a field.
adapt_field_to_gpu(field::Function, ::CPU) = field

_adapt_E_to_gpu(E, backend::Backend, B_host, B_gpu) = adapt_field_to_gpu(E, backend)

"""
    adapt_params(p, backend::Backend)

Adapt parameter container `p` for device execution.
Default implementation adapts the field functions `p.E` and `p.B`.
"""
adapt_params(p, ::CPU) = p
adapt_params(pp::PerParticleParams, ::CPU) = pp

function adapt_params(pp::PerParticleParams, backend::Backend)
    base_gpu = adapt_params(pp.base, backend)
    props_gpu = _is_on_backend(pp.props, backend) ? pp.props : Adapt.adapt(backend, pp.props)
    return PerParticleParams(base_gpu, props_gpu)
end

function adapt_params(p, backend::Backend)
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

@inline function boris_update_xv!(i, xv_in, xv_out, p, dt, t, alg)
    @inbounds begin
        r = SVector(xv_in[i, 1], xv_in[i, 2], xv_in[i, 3])
        v_half = SVector(xv_in[i, 4], xv_in[i, 5], xv_in[i, 6])
    end

    p_i = _particle_params(p, i)
    r_new, v_half_new = advance_boris(v_half, r, dt, t, p_i, alg)

    @inbounds begin
        xv_out[i, 1] = r_new[1]
        xv_out[i, 2] = r_new[2]
        xv_out[i, 3] = r_new[3]
        xv_out[i, 4] = v_half_new[1]
        xv_out[i, 5] = v_half_new[2]
        xv_out[i, 6] = v_half_new[3]
    end

    return
end

@inline function boris_retard_v!(i, xv_in, xv_out, p, dt, t, alg)
    @inbounds begin
        r = SVector(xv_in[i, 1], xv_in[i, 2], xv_in[i, 3])
        v = SVector(xv_in[i, 4], xv_in[i, 5], xv_in[i, 6])
    end

    p_i = _particle_params(p, i)
    v_half = update_velocity_half(v, r, dt, t, p_i, alg)

    @inbounds begin
        xv_out[i, 4] = v_half[1]
        xv_out[i, 5] = v_half[2]
        xv_out[i, 6] = v_half[3]
    end

    return
end

@kernel function boris_velocity_kernel!(
        xv_out, @Const(xv_in), p, @Const(dt), @Const(t), @Const(offset), @Const(alg)
    )
    idx = @index(Global)
    i = idx + offset
    boris_retard_v!(i, xv_in, xv_out, p, dt, t, alg)
end

@kernel function boris_update_kernel!(
        @Const(xv_in), xv_out, p, @Const(dt), @Const(t), @Const(offset), @Const(alg)
    )
    idx = @index(Global)
    i = idx + offset
    boris_update_xv!(i, xv_in, xv_out, p, dt, t, alg)
end

@inline function boris_step!(
        backend::Backend, xv_in, xv_out, p, dt, t, irange, workgroup_size, alg
    )
    offset = irange.start - 1
    n_particles = length(irange)
    kernel! = boris_update_kernel!(backend, workgroup_size)
    kernel!(xv_in, xv_out, p, dt, t, offset, alg; ndrange = n_particles)
    _sync(backend)
    return
end

@inline function boris_step!(::CPU, xv_in, xv_out, p, dt, t, irange, workgroup_size, alg)
    @inbounds for i in irange
        boris_update_xv!(i, xv_in, xv_out, p, dt, t, alg)
    end
    return
end

@inline function boris_velocity_step!(
        backend::Backend, xv_in, xv_out, p, dt, t, irange, workgroup_size, alg
    )
    offset = irange.start - 1
    n_particles = length(irange)
    kernel! = boris_velocity_kernel!(backend, workgroup_size)
    kernel!(xv_out, xv_in, p, dt, t, offset, alg; ndrange = n_particles)
    _sync(backend)
    return
end

@inline function boris_velocity_step!(
        ::CPU, xv_in, xv_out, p, dt, t, irange, workgroup_size, alg
    )
    @inbounds for i in irange
        boris_retard_v!(i, xv_in, xv_out, p, dt, t, alg)
    end
    return
end

# The trajectory kernels below provide both unchecked and checked paths.
# Unchecked kernels retain maximum occupancy and zero register or branching
# overhead when no out-of-domain callback is requested.
#
# `status[i]` reports how a trace ended: `0` when it ran the full time span, and
# otherwise the 1-based index of the rejected step, which is `1` when the very
# first step is rejected. The last state inside the domain is then the one at
# `t0 + (status[i] - 1) * dt`. `nout_out[i]` holds how many states were saved
# for a trace that stopped early; a trace that ran to completion always saves
# `nout` of them, so it is left unwritten there.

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

@kernel function _freeze_trailing_kernel!(u, @Const(status), @Const(nout_out), @Const(nout))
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
