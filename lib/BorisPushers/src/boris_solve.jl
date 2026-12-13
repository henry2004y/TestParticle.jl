# Direct SciMLBase.__solve fast path bypassing OrdinaryDiffEqCore for simple solves.

@inline _saveat_has(::Tuple{}, t) = false
@inline _saveat_has(saveat::Number, t) = false
@inline _saveat_has(saveat, t) = t in saveat

@inline _boris_has_isoutside(::typeof(ODE_DEFAULT_ISOUTOFDOMAIN)) = false
@inline _boris_has_isoutside(::Nothing) = false
@inline _boris_has_isoutside(::Any) = true

@inline _boris_has_callback(::Nothing) = false
@inline _boris_has_callback(cb::SciMLBase.CallbackSet) = !isempty(cb)
@inline _boris_has_callback(::Any) = true

@inline function _boris_has_prob_kwargs(prob)
    hasproperty(prob, :kwargs) || return false
    kw = prob.kwargs
    isempty(kw) && return false
    for k in keys(kw)
        if k === :callback
            _boris_has_callback(kw[:callback]) && return true
        else
            return true
        end
    end
    return false
end

@inline _state_container_type(::StaticArray, ::Type{T}) where {T} = SVector{6, T}
@inline _state_container_type(::AbstractVector, ::Type{T}) where {T} = Vector{T}

@inline function _pack_boris_state(
        ::Type{SVector{6, T}}, r::SVector{3, T}, v::SVector{3, T}
    ) where {T}
    return vcat(r, v)
end

@inline function _pack_boris_state(
        ::Type{Vector{T}}, r::SVector{3, T}, v::SVector{3, T}
    ) where {T}
    return T[r[1], r[2], r[3], v[1], v[2], v[3]]
end

@inline function _direct_boris_time_type(t0_raw, t1_raw, dt, dtmin, dtmax, adaptive::Bool)
    T_t = float(promote_type(typeof(t0_raw), typeof(t1_raw)))
    if dt !== nothing
        T_dt = adaptive ? typeof(SciMLBase.value(float(dt))) : float(typeof(dt))
        T_t = promote_type(T_t, T_dt)
    end
    if dtmin !== nothing
        T_t = promote_type(T_t, typeof(SciMLBase.value(float(dtmin))))
    end
    if dtmax !== nothing
        T_t = promote_type(T_t, typeof(SciMLBase.value(float(dtmax))))
    end
    return T_t
end

@inline function _direct_boris_state_type(
        u0, v_raw::SVector{3}, ::Type{T_t}, fields0::CachedFields
    ) where {T_t}
    T0 = promote_type(float(eltype(u0)), T_t)
    return _step_eltype(
        SVector{3, T0}(v_raw), fields0.q2m, one(T_t),
        fields0.E.value, fields0.B.value, fields0.c, fields0.a_ext
    )
end

function _build_boris_solution(
        prob::AbstractODEProblem, alg::AbstractBoris,
        ts::Vector{T_t}, us::Vector{S}, naccept::Int, retcode::ReturnCode.T
    ) where {T_t, S}
    interp = LinearInterpolation(ts, us)
    stats = SciMLBase.DEStats(0)
    stats.naccept = naccept
    return build_solution(prob, alg, ts, us; interp, retcode, stats)
end

@inline function _push_end_if_needed!(
        ts::Vector{T_t}, us::Vector{S}, save_end::Bool, t::T_t, u::S
    ) where {T_t, S}
    if save_end && (isempty(ts) || SciMLBase.value(ts[end]) != SciMLBase.value(t))
        push!(ts, t)
        push!(us, u)
    end
    return nothing
end

@inline function _emit_saveat!(
        ts::Vector{T_t}, us::Vector{S}, plan::SavingPlan{T_t}, isave::Int,
        t_cur::T_t, u_cur::S, t_next::T_t, u_next::S
    ) where {T_t, S}
    nsave = length(plan.times)
    t_next_v = SciMLBase.value(t_next)
    while isave <= nsave &&
            saveat_reached(SciMLBase.value(plan.times[isave]), t_next_v, plan.dir)
        t_target = plan.times[isave]
        push!(ts, t_target)
        u_save = SciMLBase.value(t_target) == t_next_v ? u_next :
            saveat_interpolate(t_cur, u_cur, t_next, u_next, t_target)
        push!(us, u_save)
        isave += 1
    end
    return isave
end

@inline function _check_boris_dt(t0_val, t1_val, dt_val, alg)
    iszero(dt_val) && throw(ArgumentError("Time step `dt` must not be zero."))
    sign(dt_val) == sign(t1_val - t0_val) || throw(
        ArgumentError(
            "dt must have the same sign as tspan[2] - tspan[1] for " *
                "$(nameof(typeof(alg)))."
        )
    )
    timescale = max(abs(t0_val), abs(t1_val), abs(t1_val - t0_val))
    min_dt = 10 * eps(typeof(dt_val)) * timescale
    abs(dt_val) < min_dt && throw(
        ArgumentError("time step dt is too small, violating min_dt = 10 * eps(typeof(dt))")
    )
    return nothing
end

function _fixed_step_plan(t0::T_t, t1::T_t, dt, maxiters::Int, alg) where {T_t}
    dt === nothing && throw(
        ArgumentError("$(nameof(typeof(alg))) needs a time step `dt`.")
    )
    dt_T = T_t(dt)
    ttotal = t1 - t0
    dt_val = SciMLBase.value(dt_T)
    ttotal_val = SciMLBase.value(ttotal)
    t0_val = SciMLBase.value(t0)
    t1_val = SciMLBase.value(t1)
    _check_boris_dt(t0_val, t1_val, dt_val, alg)

    n_raw = ttotal_val / dt_val
    n_round = round(Int, n_raw)
    scale = max(abs(t0_val), abs(t1_val), abs(dt_val))
    exact_tol = 100 * eps(typeof(t0_val)) * scale
    exact_steps = n_round > 0 && abs(t0_val + n_round * dt_val - t1_val) <= exact_tol
    if exact_steps
        n_full = n_round
        has_tail = false
        dt_last = dt_T
    else
        n_full = floor(Int, abs(n_raw))
        dt_last = t1 - (t0 + n_full * dt_T)
        has_tail = !iszero(SciMLBase.value(dt_last))
        if !has_tail && n_full == 0
            n_full = 1
            dt_last = ttotal
        end
    end
    nt_total = n_full + (has_tail ? 1 : 0)
    nt_total > maxiters && throw(
        ArgumentError("number of iterations nt ($nt_total) exceeds maxiters ($maxiters).")
    )
    return dt_T, has_tail, dt_last, nt_total
end

@inline function _propose_boris_dt(
        ::Type{T_t}, B, v_node, q2m, c, safety, tdir::T_t,
        dtmin_val::T_t, dtmax_val::T_t, fallback_dt::T_t
    ) where {T_t}
    B_val = map(SciMLBase.value, B)
    v_val = map(SciMLBase.value, v_node)
    c_val = c === nothing ? nothing : SciMLBase.value(c)
    raw = _gyroperiod_dt(
        B_val, v_val, SciMLBase.value(q2m), c_val, T_t(SciMLBase.value(safety))
    )
    dt_mag = if raw === nothing
        isfinite(dtmax_val) ? dtmax_val : abs(fallback_dt)
    else
        clamp(T_t(raw), dtmin_val, dtmax_val)
    end
    return tdir * dt_mag
end

function _adaptive_initial_dt(
        t0::T_t, t1::T_t, dt, fields0::CachedFields, v, alg,
        dtmin_val::T_p, dtmax_val::T_p
    ) where {T_t, T_p}
    t0_v = SciMLBase.value(t0)
    t1_v = SciMLBase.value(t1)
    tdir = t1_v > t0_v ? one(T_p) : -one(T_p)
    dt_prop = if dt !== nothing
        d = T_p(SciMLBase.value(dt))
        _check_boris_dt(t0_v, t1_v, d, alg)
        tdir * clamp(abs(d), dtmin_val, dtmax_val)
    else
        d = _propose_boris_dt(
            T_p, fields0.B.value, v, fields0.q2m, fields0.c,
            alg.safety, tdir, dtmin_val, dtmax_val, zero(T_p)
        )
        iszero(d) && throw(
            ArgumentError("Magnetic field vanishes at tspan[1]; pass `dt` or `dtmax`.")
        )
        d
    end
    rem_init = t1 - t0
    return tdir * dt_prop >= tdir * SciMLBase.value(rem_init) ? rem_init : T_t(dt_prop)
end

function _solve_boris_loop(
        ::Val{Adaptive}, prob::AbstractODEProblem, alg::AbstractBoris,
        ::Type{T_t}, ::Type{S}, r::SVector{3, T_u}, v::SVector{3, T_u},
        t0::T_t, t1::T_t, fields0::CachedFields, dt,
        saveat, save_everystep::Bool, save_start::Bool, save_end::Bool, save_on::Bool,
        dtmin, dtmax, maxiters::Int, isoutside::F
    ) where {Adaptive, T_t, T_u, S, F}
    T_p = typeof(SciMLBase.value(zero(T_t)))
    if Adaptive
        t0_v = SciMLBase.value(t0)
        t1_v = SciMLBase.value(t1)
        tdir = t1_v > t0_v ? one(T_p) : -one(T_p)
        dtmin_val = dtmin === nothing ? zero(T_p) : abs(T_p(SciMLBase.value(dtmin)))
        dtmax_val = dtmax === nothing ? T_p(Inf) : abs(T_p(SciMLBase.value(dtmax)))
        dt_T = zero(T_t)
        has_tail = false
        dt_last = zero(T_t)
        n_iters = maxiters
        dt_cur = _adaptive_initial_dt(t0, t1, dt, fields0, v, alg, dtmin_val, dtmax_val)
        dt_prev = dt_cur
    else
        tdir = zero(T_p)
        dtmin_val = zero(T_p)
        dtmax_val = zero(T_p)
        dt_T, has_tail, dt_last, n_iters = _fixed_step_plan(t0, t1, dt, maxiters, alg)
        dt_cur = dt_T
        dt_prev = (has_tail && n_iters == 1) ? dt_last : dt_T
    end

    p = prob.p
    plan = SavingPlan(saveat, (t0, t1), T_t)
    use_save = save_on && use_saveat(plan)
    eff_everystep = save_on && save_everystep
    nsave = length(plan.times)
    isave = 1
    check_out = _boris_has_isoutside(isoutside)

    ts = T_t[]
    us = S[]
    if !Adaptive && !check_out
        n_out = Int(save_start) +
            (use_save ? nsave : 0) +
            (eff_everystep ? max(n_iters - 1, 0) : 0) +
            Int(save_end)
        sizehint!(ts, n_out)
        sizehint!(us, n_out)
    elseif use_save
        n_out = Int(save_start) + nsave + Int(save_end)
        sizehint!(ts, n_out)
        sizehint!(us, n_out)
    end

    u_cur = _pack_boris_state(S, r, v)
    if save_start
        push!(ts, t0)
        push!(us, u_cur)
    end

    v_half = update_velocity_half(v, r, dt_prev, t0, fields0, alg)
    fields = fields0
    has_cached = true
    have_node_cur = true
    t_cur = t0
    retcode = ReturnCode.Success
    naccept = 0
    reached_end = false

    for it in 1:n_iters
        if Adaptive
            rem_t = t1 - t_cur
            rem_v = SciMLBase.value(rem_t)
            dt_v = SciMLBase.value(dt_cur)
            if tdir * dt_v < tdir * rem_v &&
                    SciMLBase.value(t_cur + dt_cur) == SciMLBase.value(t_cur)
                _push_end_if_needed!(ts, us, save_end, t_cur, u_cur)
                retcode = ReturnCode.DtLessThanMin
                break
            end
            scale = max(abs(SciMLBase.value(t0)), abs(SciMLBase.value(t1)), abs(dt_v))
            is_last = (tdir * dt_v >= tdir * rem_v) ||
                abs(rem_v - dt_v) <= min(10 * eps(T_p) * scale, T_p(0.5) * abs(dt_v))
            dt_step = is_last ? rem_t : dt_cur
            t_next = is_last ? t1 : t_cur + dt_step
        else
            is_last = it == n_iters
            dt_step = (is_last && has_tail) ? dt_last : dt_T
            t_next = is_last ? t1 : t0 + it * dt_T
        end

        need_interp = use_save && isave <= nsave && saveat_reached(
            SciMLBase.value(plan.times[isave]), SciMLBase.value(t_next), plan.dir
        )
        need_next_node = Adaptive || (eff_everystep && !is_last) ||
            check_out || need_interp || (is_last && save_end)

        if !Adaptive && need_interp && !have_node_cur
            if !has_cached
                fields = _node_fields(p, r, t_cur)
                has_cached = true
            end
            v_cur_node = update_velocity_node(v_half, r, dt_prev, t_cur, fields, alg)
            u_cur = _pack_boris_state(S, r, v_cur_node)
            have_node_cur = true
        end

        if dt_step !== dt_prev
            if !Adaptive && !has_cached
                fields = _node_fields(p, r, t_cur)
                has_cached = true
            end
            v_half = update_velocity_resync(
                v_half, r, dt_prev, dt_step, t_cur, fields, alg
            )
            dt_prev = dt_step
        end

        r_new, v_half_new = if Adaptive || has_cached
            advance_boris(v_half, r, dt_step, t_cur, fields, alg)
        else
            advance_boris(v_half, r, dt_step, t_cur, p, alg)
        end

        if need_next_node
            fields_next = _node_fields(p, r_new, t_next)
            v_node = update_velocity_node(
                v_half_new, r_new, dt_step, t_next, fields_next, alg
            )
            u_next = _pack_boris_state(S, r_new, v_node)
            if check_out && isoutside(u_next, p, t_next)
                _push_end_if_needed!(ts, us, save_end, t_cur, u_cur)
                retcode = ReturnCode.Terminated
                break
            end
            naccept += 1
            if need_interp
                isave = _emit_saveat!(
                    ts, us, plan, isave, t_cur, u_cur, t_next, u_next
                )
            end
            _push_end_if_needed!(
                ts, us, (eff_everystep && !is_last) || (is_last && save_end),
                t_next, u_next
            )
            r = r_new
            v_half = v_half_new
            t_cur = t_next
            u_cur = u_next
            fields = fields_next
            has_cached = true
            have_node_cur = true
            if Adaptive
                if is_last
                    reached_end = true
                    break
                end
                dt_cur = T_t(
                    _propose_boris_dt(
                        T_p, fields.B.value, v_node, fields.q2m, fields.c,
                        alg.safety, tdir, dtmin_val, dtmax_val, SciMLBase.value(dt_prev)
                    )
                )
            end
        else
            naccept += 1
            r = r_new
            v_half = v_half_new
            t_cur = t_next
            has_cached = false
            have_node_cur = false
        end
    end

    if Adaptive && retcode == ReturnCode.Success && !reached_end
        retcode = ReturnCode.MaxIters
        _push_end_if_needed!(ts, us, save_end, t_cur, u_cur)
    end

    return _build_boris_solution(prob, alg, ts, us, naccept, retcode)
end

Base.@constprop :aggressive function _solve_boris_direct(
        prob::AbstractODEProblem, alg::AbstractBoris,
        dt, adaptive::Bool, saveat,
        save_everystep::Bool, save_start::Bool, save_end::Bool, save_on::Bool,
        dtmin, dtmax, maxiters::Int, isoutside::F
    ) where {F}
    adaptive && !SciMLBase.isadaptive(alg) && throw(
        ArgumentError("$(nameof(typeof(alg))) does not support adaptive stepping.")
    )
    maxiters >= 0 || throw(ArgumentError("maxiters must be non-negative; got $maxiters."))
    if dtmin !== nothing
        SciMLBase.value(dtmin) >= 0 ||
            throw(ArgumentError("dtmin must be non-negative; got $dtmin."))
    end
    if dtmax !== nothing
        SciMLBase.value(dtmax) > 0 ||
            throw(ArgumentError("dtmax must be positive; got $dtmax."))
    end
    if dtmin !== nothing && dtmax !== nothing &&
            SciMLBase.value(dtmin) > SciMLBase.value(dtmax)
        throw(ArgumentError("dtmin ($dtmin) must not exceed dtmax ($dtmax)."))
    end

    u0 = prob.u0
    p = prob.p
    r_raw = SVector{3}(u0[1], u0[2], u0[3])
    v_raw = SVector{3}(u0[4], u0[5], u0[6])
    t0_raw, t1_raw = prob.tspan[1], prob.tspan[2]

    T_t = _direct_boris_time_type(t0_raw, t1_raw, dt, dtmin, dtmax, adaptive)
    t0 = T_t(t0_raw)
    t1 = T_t(t1_raw)

    fields0 = _node_fields(p, r_raw, t0)
    T_u = _direct_boris_state_type(u0, v_raw, T_t, fields0)
    S = _state_container_type(u0, T_u)
    r = SVector{3, T_u}(r_raw)
    v = SVector{3, T_u}(v_raw)

    if SciMLBase.value(t0) == SciMLBase.value(t1)
        ts = T_t[]
        us = S[]
        if save_start || save_end
            push!(ts, t0)
            push!(us, _pack_boris_state(S, r, v))
        end
        return _build_boris_solution(prob, alg, ts, us, 0, ReturnCode.Success)
    end

    if adaptive
        return _solve_boris_loop(
            Val(true), prob, alg, T_t, S, r, v, t0, t1, fields0, dt,
            saveat, save_everystep, save_start, save_end, save_on,
            dtmin, dtmax, maxiters, isoutside
        )
    else
        return _solve_boris_loop(
            Val(false), prob, alg, T_t, S, r, v, t0, t1, fields0, dt,
            saveat, save_everystep, save_start, save_end, save_on,
            dtmin, dtmax, maxiters, isoutside
        )
    end
end

@noinline function _fallback_solve_boris(
        prob::AbstractODEProblem, alg::AbstractBoris, args...;
        dt, adaptive::Bool, saveat, save_everystep::Bool,
        save_start::Bool, save_end, save_on::Bool, dense::Bool,
        dtmin, dtmax, maxiters::Int, callback, verbose, kwargs...
    )
    kw = (
        ; dt, adaptive, saveat, save_everystep, save_start, save_end,
        save_on, dense, maxiters, callback, kwargs...,
    )
    dtmin !== nothing && (kw = (; kw..., dtmin))
    dtmax !== nothing && (kw = (; kw..., dtmax))
    verbose !== nothing && (kw = (; kw..., verbose))
    integrator = SciMLBase.__init(prob, alg, args...; kw...)
    SciMLBase.solve!(integrator)
    return integrator.sol
end

Base.@constprop :aggressive function SciMLBase.__solve(
        prob::AbstractODEProblem, alg::AbstractBoris, args...;
        dt = nothing,
        adaptive::Bool = SciMLBase.isadaptive(alg),
        saveat = (),
        save_everystep::Bool = isempty(saveat),
        save_start::Bool = save_everystep || isempty(saveat) ||
            saveat isa Number || _saveat_has(saveat, prob.tspan[1]),
        save_end = nothing,
        save_on::Bool = true,
        dense::Bool = false,
        dtmin = nothing,
        dtmax = nothing,
        maxiters::Int = SciMLBase.isadaptive(alg) ? 1_000_000 : typemax(Int),
        isoutside::F = ODE_DEFAULT_ISOUTOFDOMAIN,
        callback = nothing,
        verbose = nothing,
        kwargs...
    ) where {F}
    save_end_bool = save_end === nothing ?
        (
            save_everystep || isempty(saveat) ||
            saveat isa Number || _saveat_has(saveat, prob.tspan[2])
        ) :
        Bool(save_end)

    if isempty(args) && !_boris_has_callback(callback) && !_boris_has_prob_kwargs(prob) &&
            !dense && isempty(kwargs)
        return _solve_boris_direct(
            prob, alg, dt, adaptive, saveat,
            save_everystep, save_start, save_end_bool, save_on,
            dtmin, dtmax, maxiters, isoutside
        )
    end

    if _boris_has_isoutside(isoutside)
        cb_out = DiscreteCallback(
            (u, t, integrator) -> isoutside(u, integrator.p, t),
            integrator -> (
                integrator.u = integrator.uprev;
                SciMLBase.terminate!(integrator)
            )
        )
        cb_eff = _boris_has_callback(callback) ?
            SciMLBase.CallbackSet(cb_out, callback) : cb_out
    else
        cb_eff = callback
    end

    return _fallback_solve_boris(
        prob, alg, args...;
        dt, adaptive, saveat, save_everystep, save_start, save_end, save_on,
        dense, dtmin, dtmax, maxiters, callback = cb_eff, verbose, kwargs...
    )
end
