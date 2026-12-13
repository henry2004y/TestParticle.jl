# Fast-path solve! for fixed-step AbstractBoris on ODEIntegrator.

@inline function _can_fastpath_boris(integrator::ODEIntegrator{<:AbstractBoris})
    opts = integrator.opts
    t0, t1 = integrator.sol.prob.tspan
    dt = integrator.dt
    (dt isa AbstractFloat && t0 isa AbstractFloat && t1 isa AbstractFloat) || return false
    iszero(dt) && return false

    !opts.adaptive || return false
    isempty(opts.callback.continuous_callbacks) || return false
    isempty(opts.callback.discrete_callbacks) || return false
    opts.isoutofdomain === ODE_DEFAULT_ISOUTOFDOMAIN || return false
    opts.save_idxs === nothing || return false
    isempty(opts.saveat) || return false
    length(opts.tstops) <= 1 || return false
    if !isempty(opts.tstops)
        first(opts.tstops) == integrator.tdir * t1 || return false
    end

    nt = round(Int, (t1 - t0) / dt)
    nt > 0 || return false
    isapprox(t0 + nt * dt, t1; atol = 100 * eps(typeof(dt))) || return false

    return true
end

function SciMLBase.solve!(integrator::ODEIntegrator{<:AbstractBoris})
    if !_can_fastpath_boris(integrator)
        return invoke(SciMLBase.solve!, Tuple{ODEIntegrator}, integrator)
    end

    dt = integrator.dt
    t0, t1 = integrator.sol.prob.tspan
    p = integrator.p
    alg = integrator.alg
    u = integrator.u
    opts = integrator.opts
    r = SVector(u[1], u[2], u[3])

    nt = round(Int, (t1 - t0) / dt)

    cache = integrator.cache
    v_half = cache.v_half
    fields = cache.fields

    save_everystep = opts.save_everystep && opts.save_on

    if !save_everystep
        t = t0
        r, v_half = advance_boris(v_half, r, dt, t, fields, alg)
        t = (nt == 1) ? t1 : (t0 + dt)
        for i in 2:nt
            r, v_half = advance_boris(v_half, r, dt, t, p, alg)
            t = (i == nt) ? t1 : (t0 + i * dt)
        end
        v_node = update_velocity_node(v_half, r, dt, t1, p, alg)
        u_final = u isa SVector ? vcat(r, v_node) :
            typeof(u)([r[1], r[2], r[3], v_node[1], v_node[2], v_node[3]])
        integrator.u = u_final
        integrator.t = t1
        if opts.save_end
            push!(integrator.sol.u, u_final)
            push!(integrator.sol.t, t1)
        end
    else
        sol_u = integrator.sol.u
        sol_t = integrator.sol.t
        idx = length(sol_u)
        n_save = opts.save_end ? nt : (nt - 1)
        nout = idx + n_save
        resize!(sol_u, nout)
        resize!(sol_t, nout)
        t = t0
        v_node = cache.v_half
        for i in 1:nt
            r, v_half = advance_boris(v_half, r, dt, t, fields, alg)
            t = (i == nt) ? t1 : (t0 + i * dt)
            fields = _node_fields(p, r, t)
            v_node = update_velocity_node(v_half, r, dt, t, fields, alg)
            if i < nt || opts.save_end
                u_node = u isa SVector ? vcat(r, v_node) :
                    typeof(u)([r[1], r[2], r[3], v_node[1], v_node[2], v_node[3]])
                idx += 1
                sol_u[idx] = u_node
                sol_t[idx] = t
            end
        end
        u_final = u isa SVector ? vcat(r, v_node) :
            typeof(u)([r[1], r[2], r[3], v_node[1], v_node[2], v_node[3]])
        integrator.u = u_final
        integrator.t = t1
        cache.fields = fields
    end

    integrator.sol.stats.naccept = nt
    integrator.sol = SciMLBase.solution_new_retcode(integrator.sol, ReturnCode.Success)
    return integrator.sol
end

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
    dt !== nothing && (T_t = promote_type(T_t, float(typeof(dt))))
    dtmin !== nothing && (T_t = promote_type(T_t, float(typeof(dtmin))))
    dtmax !== nothing && (T_t = promote_type(T_t, float(typeof(dtmax))))
    return adaptive ? typeof(SciMLBase.value(zero(T_t))) : T_t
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
        push!(us, saveat_interpolate(t_cur, u_cur, t_next, u_next, t_target))
        isave += 1
    end
    return isave
end

function _solve_boris_direct_fixed(
        prob::AbstractODEProblem, alg::AbstractBoris,
        ::Type{T_t}, ::Type{S}, r::SVector{3, T_u}, v::SVector{3, T_u},
        t0::T_t, t1::T_t, fields0::CachedFields, dt,
        saveat, save_everystep::Bool, save_start::Bool, save_end::Bool, save_on::Bool,
        maxiters::Int, isoutside::F
    ) where {T_t, T_u, S, F}
    dt === nothing && throw(
        ArgumentError("$(nameof(typeof(alg))) needs a time step `dt`.")
    )
    dt_T = T_t(dt)
    ttotal = t1 - t0
    dt_val = SciMLBase.value(dt_T)
    ttotal_val = SciMLBase.value(ttotal)
    iszero(dt_val) && throw(ArgumentError("Time step `dt` must not be zero."))
    sign(dt_val) == sign(ttotal_val) || throw(
        ArgumentError(
            "dt must have the same sign as tspan[2] - tspan[1] for " *
                "$(nameof(typeof(alg)))."
        )
    )

    p = prob.p
    t0_val = SciMLBase.value(t0)
    t1_val = SciMLBase.value(t1)
    timescale = max(abs(t0_val), abs(t1_val), abs(ttotal_val))
    min_dt = 10 * eps(typeof(dt_val)) * timescale
    abs(dt_val) < min_dt && throw(
        ArgumentError("time step dt is too small, violating min_dt = 10 * eps(typeof(dt))")
    )
    n_raw = ttotal_val / dt_val
    n_round = round(Int, n_raw)
    scale = max(abs(t0_val), abs(t1_val), abs(dt_val))
    exact_tol = 100 * eps(typeof(t0_val)) * scale
    exact_steps = n_round > 0 &&
        abs(t0_val + n_round * dt_val - t1_val) <= exact_tol
    if exact_steps
        n_full = n_round
        has_tail = false
        dt_last = dt_T
    else
        n_full = floor(Int, abs(n_raw))
        t_before_tail = t0 + n_full * dt_T
        dt_last = t1 - t_before_tail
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

    plan = SavingPlan(saveat, (t0, t1), T_t)
    use_save = save_on && use_saveat(plan)
    eff_everystep = save_on && save_everystep && !use_save
    nsave = length(plan.times)
    isave = 1
    check_out = _boris_has_isoutside(isoutside)

    ts = T_t[]
    us = S[]
    u_cur = _pack_boris_state(S, r, v)
    if save_start
        push!(ts, t0)
        push!(us, u_cur)
    end

    dt_prev = n_full > 0 ? dt_T : dt_last
    v_half = update_velocity_half(v, r, dt_prev, t0, fields0, alg)
    fields = fields0
    has_cached = true
    have_node_cur = true
    t_cur = t0
    retcode = ReturnCode.Success
    naccept = 0

    for it in 1:nt_total
        is_last = it == nt_total
        dt_step = (is_last && has_tail) ? dt_last : dt_T
        t_next = is_last ? t1 : t0 + it * dt_T

        need_interp = use_save && isave <= nsave && saveat_reached(
            SciMLBase.value(plan.times[isave]), SciMLBase.value(t_next), plan.dir
        )
        need_next_node = (eff_everystep && !is_last) || check_out ||
            need_interp || (is_last && save_end)

        if need_interp && !have_node_cur
            if !has_cached
                fields = _node_fields(p, r, t_cur)
                has_cached = true
            end
            v_cur_node = update_velocity_node(v_half, r, dt_prev, t_cur, fields, alg)
            u_cur = _pack_boris_state(S, r, v_cur_node)
            have_node_cur = true
        end

        if dt_step != dt_prev
            if !has_cached
                fields = _node_fields(p, r, t_cur)
                has_cached = true
            end
            v_half = update_velocity_resync(
                v_half, r, dt_prev, dt_step, t_cur, fields, alg
            )
            dt_prev = dt_step
        end

        r_new, v_half_new = if has_cached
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
                if save_end && (isempty(ts) || ts[end] != t_cur)
                    push!(ts, t_cur)
                    push!(us, u_cur)
                end
                retcode = ReturnCode.Terminated
                break
            end
            naccept += 1
            if need_interp
                isave = _emit_saveat!(
                    ts, us, plan, isave, t_cur, u_cur, t_next, u_next
                )
            end
            if (eff_everystep && !is_last) || (is_last && save_end)
                push!(ts, t_next)
                push!(us, u_next)
            end
            r = r_new
            v_half = v_half_new
            t_cur = t_next
            u_cur = u_next
            fields = fields_next
            has_cached = true
            have_node_cur = true
        else
            naccept += 1
            r = r_new
            v_half = v_half_new
            t_cur = t_next
            has_cached = false
            have_node_cur = false
        end
    end

    return _build_boris_solution(prob, alg, ts, us, naccept, retcode)
end

@inline function _propose_boris_dt(
        ::Type{T_t}, B, v_node, q2m, c, safety, tdir::T_t,
        dtmin_val::T_t, dtmax_val::T_t, fallback_dt::T_t
    ) where {T_t}
    Bmag = SciMLBase.value(norm(B))
    ω = abs(SciMLBase.value(q2m)) * Bmag
    dt_mag = if iszero(ω)
        isfinite(dtmax_val) ? dtmax_val : abs(fallback_dt)
    else
        γ = SciMLBase.value(_lorentz_factor(v_node, c))
        clamp((T_t(2π) * T_t(SciMLBase.value(safety)) * γ) / ω, dtmin_val, dtmax_val)
    end
    return tdir * dt_mag
end

function _solve_boris_direct_adaptive(
        prob::AbstractODEProblem, alg::AbstractBoris,
        ::Type{T_t}, ::Type{S}, r::SVector{3, T_u}, v::SVector{3, T_u},
        t0::T_t, t1::T_t, fields0::CachedFields, dt,
        saveat, save_everystep::Bool, save_start::Bool, save_end::Bool, save_on::Bool,
        dtmin, dtmax, maxiters::Int, isoutside::F
    ) where {T_t, T_u, S, F}
    tdir = t1 > t0 ? one(T_t) : -one(T_t)
    dtmin_val = dtmin === nothing ? zero(T_t) : abs(T_t(SciMLBase.value(dtmin)))
    dtmax_val = dtmax === nothing ? T_t(Inf) : abs(T_t(SciMLBase.value(dtmax)))

    dt_cur = if dt !== nothing
        d = T_t(SciMLBase.value(dt))
        iszero(d) && throw(ArgumentError("Time step `dt` must not be zero."))
        sign(d) == tdir || throw(
            ArgumentError(
                "dt must have the same sign as tspan[2] - tspan[1] for " *
                    "$(nameof(typeof(alg)))."
            )
        )
        d
    else
        d = _propose_boris_dt(
            T_t, fields0.B.value, v, fields0.q2m, fields0.c,
            alg.safety, tdir, dtmin_val, dtmax_val, zero(T_t)
        )
        iszero(d) && throw(
            ArgumentError("Magnetic field vanishes at tspan[1]; pass `dt` or `dtmax`.")
        )
        d
    end

    rem_init = t1 - t0
    if tdir * dt_cur >= tdir * rem_init
        dt_cur = rem_init
    end

    p = prob.p
    plan = SavingPlan(saveat, (t0, t1), T_t)
    use_save = save_on && use_saveat(plan)
    eff_everystep = save_on && save_everystep && !use_save
    nsave = length(plan.times)
    isave = 1
    check_out = _boris_has_isoutside(isoutside)

    ts = T_t[]
    us = S[]
    u_cur = _pack_boris_state(S, r, v)
    if save_start
        push!(ts, t0)
        push!(us, u_cur)
    end

    dt_prev = dt_cur
    v_half = update_velocity_half(v, r, dt_prev, t0, fields0, alg)
    fields = fields0
    t_cur = t0
    retcode = ReturnCode.Success
    naccept = 0
    reached_end = false

    for _ in 1:maxiters
        rem_t = t1 - t_cur
        scale = max(abs(t0), abs(t1), abs(dt_cur))
        is_last = (tdir * dt_cur >= tdir * rem_t) ||
            abs(rem_t - dt_cur) <= 10 * eps(T_t) * scale
        dt_step = is_last ? rem_t : dt_cur

        if dt_step != dt_prev
            v_half = update_velocity_resync(
                v_half, r, dt_prev, dt_step, t_cur, fields, alg
            )
            dt_prev = dt_step
        end

        r_new, v_half_new = advance_boris(v_half, r, dt_step, t_cur, fields, alg)
        t_next = is_last ? t1 : t_cur + dt_step
        fields_next = _node_fields(p, r_new, t_next)
        v_node = update_velocity_node(
            v_half_new, r_new, dt_step, t_next, fields_next, alg
        )
        u_next = _pack_boris_state(S, r_new, v_node)

        if check_out && isoutside(u_next, p, t_next)
            if save_end && (isempty(ts) || ts[end] != t_cur)
                push!(ts, t_cur)
                push!(us, u_cur)
            end
            retcode = ReturnCode.Terminated
            break
        end

        naccept += 1
        if use_save && isave <= nsave
            isave = _emit_saveat!(ts, us, plan, isave, t_cur, u_cur, t_next, u_next)
        end
        if (eff_everystep && !is_last) || (is_last && save_end)
            push!(ts, t_next)
            push!(us, u_next)
        end

        r = r_new
        v_half = v_half_new
        t_cur = t_next
        u_cur = u_next
        fields = fields_next

        if is_last
            reached_end = true
            break
        end

        dt_cur = _propose_boris_dt(
            T_t, fields.B.value, v_node, fields.q2m, fields.c,
            alg.safety, tdir, dtmin_val, dtmax_val, dt_prev
        )
    end

    if retcode == ReturnCode.Success && !reached_end
        retcode = ReturnCode.MaxIters
        if save_end && (isempty(ts) || ts[end] != t_cur)
            push!(ts, t_cur)
            push!(us, u_cur)
        end
    end

    return _build_boris_solution(prob, alg, ts, us, naccept, retcode)
end

function _solve_boris_direct(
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
    t0 = adaptive ? T_t(SciMLBase.value(t0_raw)) : T_t(t0_raw)
    t1 = adaptive ? T_t(SciMLBase.value(t1_raw)) : T_t(t1_raw)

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
        return _solve_boris_direct_adaptive(
            prob, alg, T_t, S, r, v, t0, t1, fields0, dt,
            saveat, save_everystep, save_start, save_end, save_on,
            dtmin, dtmax, maxiters, isoutside
        )
    else
        return _solve_boris_direct_fixed(
            prob, alg, T_t, S, r, v, t0, t1, fields0, dt,
            saveat, save_everystep, save_start, save_end, save_on,
            maxiters, isoutside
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
