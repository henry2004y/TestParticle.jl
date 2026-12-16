@inline function _step_eltype(v, q2m, dt, E_raw, B_raw, c, a_ext = nothing)
    T = float(eltype(v))
    T = _promote_ad_type(T, typeof(q2m))
    T = _promote_ad_type(T, typeof(dt))
    T = _promote_ad_type(T, eltype(E_raw))
    T = _promote_ad_type(T, eltype(B_raw))
    if c !== nothing
        T = _promote_ad_type(T, typeof(c))
    end
    if a_ext !== nothing
        T = _promote_ad_type(T, eltype(a_ext))
    end
    return T
end

@inline @muladd function _half_kick(::Type{T}, qdt2m, E, dt, ::Nothing) where {T}
    return qdt2m * E
end
@inline @muladd function _half_kick(::Type{T}, qdt2m, E, dt, a_ext) where {T}
    return qdt2m * E + (T(0.5) * T(dt)) * SVector{3, T}(a_ext)
end

@muladd function update_velocity_multistep(v, r, dt, t, n::Int, ::Val{N}, param) where {N}
    q2m, Efunc, Bfunc = param.q2m, param.E, param.B

    E_raw, B_raw = eval_fields(Efunc, Bfunc, r, t)
    a_ext = _eval_ext_accel(param, r, t)
    c = _speed_of_light(param)
    T = _step_eltype(v, q2m, dt, E_raw, B_raw, c, a_ext)
    v_T = SVector{3, T}(v)
    E = SVector{3, T}(E_raw)
    B = SVector{3, T}(B_raw)
    qdt2m = T(q2m) * (T(0.5) * T(dt))

    if a_ext === nothing
        c === nothing && return update_velocity_multistep(v_T, E, B, qdt2m, n, Val{N}())
        return update_velocity_multistep(v_T, E, B, qdt2m, inv(T(c)^2), n, Val{N}())
    else
        kick = _half_kick(T, qdt2m, E, dt, a_ext)
        c === nothing &&
            return update_velocity_multistep_kick(v_T, kick, B, qdt2m, n, Val{N}())
        return update_velocity_multistep_kick(
            v_T, kick, B, qdt2m, inv(T(c)^2), n, Val{N}()
        )
    end
end

"""
    update_velocity(v, r, dt, t, p, alg)

Advance the velocity `v` (or relativistic momentum-per-mass `γv`) by `dt`, evaluating the
fields at `(r, t)`.
"""
@inline @muladd function update_velocity(v, r, dt, t, p, ::Union{Boris, AdaptiveBoris})
    E_raw, B_raw = eval_fields(p.E, p.B, r, t)
    a_ext = _eval_ext_accel(p, r, t)
    c = _speed_of_light(p)
    T = _step_eltype(v, p.q2m, dt, E_raw, B_raw, c, a_ext)
    v_T = SVector{3, T}(v)
    qdt2m = T(p.q2m) * (T(0.5) * T(dt))
    E = SVector{3, T}(E_raw)
    B = SVector{3, T}(B_raw)
    if a_ext === nothing
        c === nothing && return update_velocity_boris(v_T, E, B, qdt2m)
        return update_velocity_boris(v_T, E, B, qdt2m, inv(T(c)^2))
    else
        kick = _half_kick(T, qdt2m, E, dt, a_ext)
        c === nothing && return update_velocity_boris_kick(v_T, kick, B, qdt2m)
        return update_velocity_boris_kick(v_T, kick, B, qdt2m, inv(T(c)^2))
    end
end

@inline @muladd function update_velocity(
        v, r, dt, t, p, alg::Union{MultistepBoris{N}, AdaptiveMultistepBoris{N}}
    ) where {N}
    return update_velocity_multistep(v, r, dt, t, alg.n, Val{N}(), p)
end

@inline @muladd function update_velocity(v, r, dt, t, p, alg::Union{Vay, AdaptiveVay})
    c = _speed_of_light(p)
    c === nothing && throw(
        ArgumentError("$(nameof(typeof(alg))) requires speed of light `c` in `p`.")
    )
    E_raw, B_raw = eval_fields(p.E, p.B, r, t)
    a_ext = _eval_ext_accel(p, r, t)
    T = _step_eltype(v, p.q2m, dt, E_raw, B_raw, c, a_ext)
    v_T = SVector{3, T}(v)
    qdt2m = T(p.q2m) * (T(0.5) * T(dt))
    E = SVector{3, T}(E_raw)
    B = SVector{3, T}(B_raw)
    if a_ext === nothing
        return update_velocity_vay(v_T, E, B, qdt2m, inv(T(c)^2))
    end
    kick = _half_kick(T, qdt2m, E, dt, a_ext)
    return update_velocity_vay_kick(v_T, kick, B, qdt2m, inv(T(c)^2))
end

@inline @muladd function update_velocity(
        v, r, dt, t, p, alg::Union{HigueraCary, AdaptiveHigueraCary}
    )
    c = _speed_of_light(p)
    c === nothing && throw(
        ArgumentError("$(nameof(typeof(alg))) requires speed of light `c` in `p`.")
    )
    E_raw, B_raw = eval_fields(p.E, p.B, r, t)
    a_ext = _eval_ext_accel(p, r, t)
    T = _step_eltype(v, p.q2m, dt, E_raw, B_raw, c, a_ext)
    v_T = SVector{3, T}(v)
    qdt2m = T(p.q2m) * (T(0.5) * T(dt))
    E = SVector{3, T}(E_raw)
    B = SVector{3, T}(B_raw)
    if a_ext === nothing
        return update_velocity_higuera_cary(v_T, E, B, qdt2m, inv(T(c)^2))
    end
    kick = _half_kick(T, qdt2m, E, dt, a_ext)
    return update_velocity_higuera_cary_kick(v_T, kick, B, qdt2m, inv(T(c)^2))
end

# The velocity is carried at the half step, as in a leapfrog scheme: the cache
# holds `v(t - dt/2)` and the node velocity is reconstructed only for output.
# Changing `dt` re-centers the stored velocity onto the new half step, which is
# what keeps the scheme time-reversible under adaptive stepping.
#
# The fields are carried the same way. A step advances with the fields at the
# node it starts from and synchronises with the fields at the node it lands on,
# and the second node is where the next step starts, so the pair is handed over
# rather than evaluated again. That is what keeps a step at one field evaluation.
@inline @muladd function boris_initialize!(integrator, cache)
    t = integrator.t
    dt = integrator.dt
    p = integrator.p
    uprev = integrator.uprev
    r = SVector(uprev[1], uprev[2], uprev[3])
    v = SVector(uprev[4], uprev[5], uprev[6])

    fields = _fields_at(cache.fields, p, r, t)
    cache.v_half = update_velocity_half(v, r, dt, t, fields, integrator.alg)
    cache.fields = fields
    cache.dt_prev = dt

    integrator.kshortsize = 0
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)

    return
end

@inline function _needs_node_velocity(integrator)
    opts = integrator.opts
    opts.save_everystep && return true
    !isempty(opts.saveat) && return true
    !isempty(opts.callback.continuous_callbacks) && return true
    !isempty(opts.callback.discrete_callbacks) && return true
    return false
end

@inline @muladd function advance_boris!(integrator, cache)
    t = integrator.t
    dt = integrator.dt
    p = integrator.p
    alg = integrator.alg
    uprev = integrator.uprev
    r = SVector(uprev[1], uprev[2], uprev[3])

    fields = _fields_at(cache.fields, p, r, t)

    v_half_prev = if cache.dt_prev == dt
        cache.v_half
    else
        update_velocity_resync(cache.v_half, r, cache.dt_prev, dt, t, fields, alg)
    end

    r_new, v_half = advance_boris(v_half_prev, r, dt, t, fields, alg)

    if _needs_node_velocity(integrator)
        fields_new = _node_fields(p, r_new, t + dt)
        v_new = update_velocity_node(v_half, r_new, dt, t + dt, fields_new, alg)
        cache.fields = fields_new
    else
        v_new = v_half
        cache.fields = fields
    end

    cache.v_half = v_half
    cache.dt_prev = dt

    return r_new, v_new
end

function initialize!(integrator, cache::BorisConstantCache)
    return boris_initialize!(integrator, cache)
end

function initialize!(integrator, cache::BorisCache)
    return boris_initialize!(integrator, cache)
end

@muladd function perform_step!(integrator, cache::BorisConstantCache, repeat_step = false)
    r_new, v_new = advance_boris!(integrator, cache)
    integrator.u = vcat(r_new, v_new)
    return integrator.u
end

@muladd function perform_step!(integrator, cache::BorisCache, repeat_step = false)
    r_new, v_new = advance_boris!(integrator, cache)
    integrator.u[1] = r_new[1]
    integrator.u[2] = r_new[2]
    integrator.u[3] = r_new[3]
    integrator.u[4] = v_new[1]
    integrator.u[5] = v_new[2]
    integrator.u[6] = v_new[3]
    return
end

function SciMLBase.reeval_internals_due_to_modification!(
        integrator::ODEIntegrator{<:AbstractBoris}, continuous_modification = true;
        callback_initializealg = nothing
    )
    u = integrator.u
    t = integrator.t
    dt = integrator.dt
    p = integrator.p
    cache = integrator.cache
    r = SVector(u[1], u[2], u[3])
    v = SVector(u[4], u[5], u[6])

    fields = _node_fields(p, r, t)
    cache.v_half = update_velocity_half(v, r, dt, t, fields, integrator.alg)
    cache.fields = fields
    cache.dt_prev = dt

    integrator.derivative_discontinuity = false
    return integrator.reeval_fsal = true
end

function postamble!(integrator::ODEIntegrator{<:AbstractBoris})
    if !_needs_node_velocity(integrator)
        cache = integrator.cache
        t = integrator.t
        r = SVector(integrator.u[1], integrator.u[2], integrator.u[3])
        fields = _fields_at(cache.fields, integrator.p, r, t)
        v_node = update_velocity_node(
            cache.v_half, r, integrator.dt, t, fields, integrator.alg
        )
        if integrator.u isa SVector
            integrator.u = vcat(r, v_node)
        else
            integrator.u[4] = v_node[1]
            integrator.u[5] = v_node[2]
            integrator.u[6] = v_node[3]
        end
        cache.fields = fields
    end
    _postamble!(integrator)
    return nothing
end
