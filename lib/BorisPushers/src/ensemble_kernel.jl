# EnsembleKernel solver for hardware backends via KernelAbstractions.jl

"""
    EnsembleKernel(backend=CPU(); workgroup_size=256, pin=nothing)

Ensemble algorithm for running particle traces on hardware backends
via KernelAbstractions.jl (such as CUDA, AMDGPU, oneAPI, Metal, or multi-threaded CPU).
When `pin = true`, host staging buffers used for data transfers to and from GPU devices
are pinned (page-locked) to maximize PCIe transfer bandwidth. When `pin === nothing` (default),
pinning is chosen automatically: enabled for GPU runs with `raw_output = true` and
particle count >= 100,000 where transfer bandwidth exceeds pinning latency, and disabled otherwise.
Explicitly passing `pin = true` or `pin = false` overrides the automatic heuristic.
"""
struct EnsembleKernel{B <: Backend} <: SciMLBase.EnsembleAlgorithm
    backend::B
    workgroup_size::Int
    pin::Union{Nothing, Bool}
end

function EnsembleKernel(
        backend::Backend = CPU();
        workgroup_size::Int = 256, pin::Union{Nothing, Bool} = nothing
    )
    return EnsembleKernel(backend, workgroup_size, pin)
end

function EnsembleKernel(backend::B, workgroup_size::Int) where {B <: Backend}
    return EnsembleKernel(backend, workgroup_size, nothing)
end

@inline _is_on_backend(::Array, ::CPU) = true
@inline _is_on_backend(::Array, ::Backend) = false
@inline _is_on_backend(a::AbstractArray, backend::Backend) = KA.get_backend(a) == backend

function _should_pin(
        backend::Backend, pin::Union{Nothing, Bool},
        raw_output::Bool, trajectories::Int
    )
    if pin !== nothing
        return pin
    end
    return !(backend isa CPU) && raw_output && trajectories >= 100_000
end

function _pin_array!(backend::Backend, a::AbstractArray)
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

function _staging_array(backend::Backend, ::Type{T}, dims; pin::Bool = false) where {T}
    a = zeros(T, dims)
    if pin
        _pin_array!(backend, a)
    end
    return a
end

function _build_saved_times(
        tspan, dt, nt, plan, save_start::Bool, save_end::Bool,
        save_everystep::Bool, ::Type{time_type}
    ) where {time_type}
    saved_times = time_type[]
    if save_start
        push!(saved_times, time_type(tspan[1]))
    end
    if use_saveat(plan)
        append!(saved_times, plan.times)
        if save_end
            push!(saved_times, time_type(tspan[2]))
        end
    elseif save_everystep
        for it in 1:nt
            if it < nt || save_end
                push!(saved_times, time_type(tspan[1] + it * dt))
            end
        end
        if nt == 0 && save_end
            push!(saved_times, time_type(tspan[2]))
        end
    elseif save_end
        push!(saved_times, time_type(tspan[2]))
    end
    return saved_times
end

function _foreach_chunked(f, n::Int)
    if n <= 16 || Threads.nthreads() == 1
        for i in 1:n
            f(i)
        end
    else
        chunks = index_chunks(1:n; n = Threads.nthreads())
        Threads.@threads for chunk in chunks
            for i in chunk
                f(i)
            end
        end
    end
    return nothing
end

"""
    _term_info(status, nout_out, i, nout) -> (terminated, n_completed, emitted)

Read how the trace of particle `i` ended from the `status` array a kernel
filled: `terminated`, the number of steps that stayed inside the domain, and
how many states were saved for it. A trace that ran the full time span saves
`nout` states and leaves `status` at zero.
"""
@inline function _term_info(
        status::AbstractVector{Int}, nout_out, i::Int, nout::Int
    )
    k = @inbounds status[i]
    k > 0 || return (false, 0, nout)
    emitted = nout_out === nothing ? nout : @inbounds(nout_out[i])
    return (true, k - 1, emitted)
end

"""
    _freeze_trailing!(u, status, nout_out, nout)

Repeat the last saved state of every trace that stopped early into the slots
it did not reach, so raw output never holds zeros for a terminated particle.
"""
function _freeze_trailing!(
        u, status::AbstractVector{Int}, nout_out::AbstractVector{Int}, nout::Int
    )
    @inbounds for i in eachindex(status)
        k = status[i]
        k > 0 || continue
        emitted = nout_out[i]
        emitted == 0 && continue
        emitted >= nout && continue
        for j in (emitted + 1):nout, c in 1:6
            u[i, c, j] = u[i, c, emitted]
        end
    end
    return u
end

_freeze_trailing!(u, ::Nothing, ::Nothing, nout::Int) = u

"""
    _terminated_flags(status, n) -> BitVector

Whether each trace stopped early because it left the domain. Without a boundary
check no trace did.
"""
function _terminated_flags(status, n::Int)
    flags = falses(n)
    status === nothing && return flags
    @inbounds for i in 1:n
        flags[i] = status[i] > 0
    end
    return flags
end

@inline function _with_particle_props(p::NamedTuple, prop::ParticleProps)
    q_i = prop.q2m * prop.m
    if hasproperty(p, :q) && hasproperty(p, :m)
        return (; p..., q = q_i, q2m = prop.q2m, m = prop.m)
    elseif hasproperty(p, :m)
        return (; p..., q2m = prop.q2m, m = prop.m)
    elseif hasproperty(p, :q)
        return (; p..., q = q_i, q2m = prop.q2m)
    else
        return (; p..., q2m = prop.q2m, m = prop.m)
    end
end
@inline _with_particle_props(p, prop::ParticleProps) =
    _SingleParticleParams(p, prop.q2m, prop.m)

@inline _particle_solution_prob(prob, p_host, i::Int) = prob
@inline function _particle_solution_prob(prob, p_host::PerParticleParams, i::Int)
    prop = @inbounds p_host.props[i]
    return SciMLBase.remake(prob; p = _with_particle_props(prob.p, prop))
end

function _unpack_endpoint_solutions!(
        sols, irange, xv_init, xv_cpu_end, saved_times, nout,
        save_start::Bool, save_end::Bool, prob, p_host, alg, ::Type{T};
        status = nothing, t0 = nothing, dt = nothing
    ) where {T}
    n_particles = length(irange)
    _foreach_chunked(n_particles) do local_i
        i = irange[local_i]
        prob_i = _particle_solution_prob(prob, p_host, i)
        terminated, n_completed, _ = status === nothing ?
            (false, 0, 0) : _term_info(status, nothing, i, nout)

        traj = Vector{SVector{6, T}}(undef, nout)
        idx = 0
        # A trace rejected on its first step has no in-domain state beyond the
        # start one, so its end slot is dropped instead of repeating the start.
        drop_end = terminated && n_completed == 0 && save_start
        if save_start
            idx += 1
            traj[idx] = SVector{6, T}(
                xv_init[i, 1], xv_init[i, 2], xv_init[i, 3],
                xv_init[i, 4], xv_init[i, 5], xv_init[i, 6]
            )
        end
        if save_end && !drop_end
            idx += 1
            traj[idx] = SVector{6, T}(
                xv_cpu_end[i, 1], xv_cpu_end[i, 2], xv_cpu_end[i, 3],
                xv_cpu_end[i, 4], xv_cpu_end[i, 5], xv_cpu_end[i, 6]
            )
        end
        t_vec = saved_times
        retcode = ReturnCode.Success
        if terminated
            retcode = ReturnCode.Terminated
            t_vec = saved_times[1:idx]
            traj = traj[1:idx]
            save_end && !drop_end && (t_vec[end] = t0 + n_completed * dt)
        end
        interp = LinearInterpolation(t_vec, traj)
        sols[local_i] = build_solution(
            prob_i, alg, t_vec, traj;
            interp, retcode, stats = nothing
        )
    end
    return sols
end

function _unpack_dense_solutions!(
        sols, irange, saved_data_buf, saved_times, nout, prob, p_host, alg, ::Type{T};
        status = nothing, nout_out = nothing, t0 = nothing, dt = nothing,
        save_end::Bool = false
    ) where {T}
    n_particles = length(irange)
    _foreach_chunked(n_particles) do local_i
        i = irange[local_i]
        prob_i = _particle_solution_prob(prob, p_host, i)
        emitted = nout
        terminated = false
        n_completed = 0
        if status !== nothing
            terminated, n_completed, emitted = _term_info(status, nout_out, i, nout)
        end

        traj = Vector{SVector{6, T}}(undef, emitted)
        for j in 1:emitted
            traj[j] = SVector{6, T}(
                saved_data_buf[i, 1, j],
                saved_data_buf[i, 2, j],
                saved_data_buf[i, 3, j],
                saved_data_buf[i, 4, j],
                saved_data_buf[i, 5, j],
                saved_data_buf[i, 6, j]
            )
        end
        t_vec = saved_times
        retcode = ReturnCode.Success
        if terminated
            retcode = ReturnCode.Terminated
            t_vec = saved_times[1:emitted]
            # The last state of a trace that stopped early sits at the last node
            # inside the domain, not at the nominal end of the time span.
            if save_end && !isempty(t_vec)
                t_vec[end] = t0 + n_completed * dt
            end
        end
        interp = LinearInterpolation(t_vec, traj)
        sols[local_i] = build_solution(
            prob_i, alg, t_vec, traj;
            interp, retcode, stats = nothing
        )
    end
    return sols
end

# The seeds of SciMLBase's ensemble solve, so CPU and kernel paths draw the same states.
function _sim_seeds(seed, trajectories)
    return isnothing(seed) ? nothing :
        SciMLBase.generate_sim_seeds(nothing, seed, trajectories)
end

@inline function _ensemble_context(i::Int, sim_seeds)
    sim_seed = isnothing(sim_seeds) ? nothing : sim_seeds[i]
    rng = isnothing(sim_seed) ? default_rng() : Xoshiro(sim_seed)
    return SciMLBase.EnsembleContext(i, 1, 0, sim_seed, rng, nothing)
end


@inline function _default_mass(p)
    hasproperty(p, :m) && return p.m
    return one(float(typeof(p.q2m)))
end

@inline _get_force(p) = hasproperty(p, :F) ? p.F : nothing
@inline function _forces_match(f_i, f_base)
    f_i === f_base && return true
    (_is_zero_force(f_i) && _is_zero_force(f_base)) && return true
    return f_i == f_base
end

function _init_particles_local!(
        xv_buf::Matrix{T}, props_buf, prob, prob_func, irange, sim_seeds, start_idx::Int
    ) where {T}
    a = first(irange)
    n_local = length(irange)
    base_q2m = prob.p.q2m
    base_m = _default_mass(prob.p)
    base_F = _get_force(prob.p)
    props_vec = props_buf
    for idx in start_idx:n_local
        i = a + idx - 1
        new_prob = prob_func(prob, _ensemble_context(i, sim_seeds))
        u0_i = new_prob.u0
        q2m_i = new_prob.p.q2m
        m_i = _default_mass(new_prob.p)
        F_i = _get_force(new_prob.p)
        _forces_match(F_i, base_F) || throw(
            ArgumentError(
                "prob_func cannot change external force `F` in EnsembleKernel; " *
                    "set `F` on the base problem instead."
            )
        )
        T_next = _promote_ad_type(T, eltype(u0_i))
        T_next = _promote_ad_type(T_next, typeof(q2m_i))
        T_next = _promote_ad_type(T_next, typeof(m_i))
        if props_vec === nothing && (q2m_i !== base_q2m || m_i !== base_m)
            props_vec = fill(
                ParticleProps(T(base_q2m), T(base_m)), size(xv_buf, 1)
            )
        end
        if T_next !== T
            xv_new = Matrix{T_next}(undef, n_local, 6)
            @inbounds for c in 1:6, r in 1:(idx - 1)
                xv_new[r, c] = xv_buf[r, c]
            end
            @inbounds for c in 1:6
                xv_new[idx, c] = u0_i[c]
            end
            props_new = if props_vec === nothing
                nothing
            else
                pv = Vector{ParticleProps{T_next}}(undef, length(props_vec))
                @inbounds for r in eachindex(pv)
                    pr = props_vec[r]
                    pv[r] = ParticleProps{T_next}(
                        T_next(pr.q2m), T_next(pr.m), T_next(pr.weight), pr.species_id
                    )
                end
                pv[idx] = ParticleProps(T_next(q2m_i), T_next(m_i))
                pv
            end
            return _init_particles_local!(
                xv_new, props_new, prob, prob_func, irange, sim_seeds, idx + 1
            )
        end
        @inbounds for c in 1:6
            xv_buf[idx, c] = u0_i[c]
        end
        if props_vec !== nothing
            @inbounds props_vec[idx] = ParticleProps(T(q2m_i), T(m_i))
        end
    end
    return xv_buf, props_vec
end

function _init_particles_chunk!(
        xv_init::Matrix{T}, props_init, prob, prob_func, irange, sim_seeds
    ) where {T}
    a = first(irange)
    base_q2m = prob.p.q2m
    base_m = _default_mass(prob.p)
    base_F = _get_force(prob.p)
    props_local = props_init === nothing ? nothing :
        fill(ParticleProps(T(base_q2m), T(base_m)), length(irange))
    for (idx, i) in enumerate(irange)
        new_prob = prob_func(prob, _ensemble_context(i, sim_seeds))
        u0_i = new_prob.u0
        q2m_i = new_prob.p.q2m
        m_i = _default_mass(new_prob.p)
        F_i = _get_force(new_prob.p)
        _forces_match(F_i, base_F) || throw(
            ArgumentError(
                "prob_func cannot change external force `F` in EnsembleKernel; " *
                    "set `F` on the base problem instead."
            )
        )
        T_next = _promote_ad_type(T, eltype(u0_i))
        T_next = _promote_ad_type(T_next, typeof(q2m_i))
        T_next = _promote_ad_type(T_next, typeof(m_i))
        if props_local === nothing && (q2m_i !== base_q2m || m_i !== base_m)
            props_local = fill(ParticleProps(T(base_q2m), T(base_m)), length(irange))
            @inbounds for r in 1:(idx - 1)
                props_local[r] = ParticleProps(T(base_q2m), T(base_m))
            end
        end
        if T_next !== T
            local_buf = Matrix{T_next}(undef, length(irange), 6)
            @inbounds for c in 1:6, r in 1:(idx - 1)
                local_buf[r, c] = xv_init[a + r - 1, c]
            end
            @inbounds for c in 1:6
                local_buf[idx, c] = u0_i[c]
            end
            props_new = if props_local === nothing
                nothing
            else
                pv = Vector{ParticleProps{T_next}}(undef, length(irange))
                @inbounds for r in 1:(idx - 1)
                    pr = props_local[r]
                    pv[r] = ParticleProps{T_next}(
                        T_next(pr.q2m), T_next(pr.m), T_next(pr.weight), pr.species_id
                    )
                end
                pv[idx] = ParticleProps(T_next(q2m_i), T_next(m_i))
                pv
            end
            xv_res, props_res = _init_particles_local!(
                local_buf, props_new, prob, prob_func, irange, sim_seeds, idx + 1
            )
            return xv_res, props_res, true
        end
        @inbounds for c in 1:6
            xv_init[i, c] = u0_i[c]
        end
        if props_local !== nothing
            @inbounds props_local[idx] = ParticleProps(T(q2m_i), T(m_i))
        end
    end
    return nothing, props_local, false
end

function _copy_override_chunk!(xv_out::Matrix, buf::Matrix, irange)
    @inbounds for c in 1:6, (idx, i) in enumerate(irange)
        xv_out[i, c] = buf[idx, c]
    end
    return nothing
end

function _init_particles!(
        xv_init::Matrix{T}, prob, ::typeof(SciMLBase.DEFAULT_PROB_FUNC),
        n_particles::Int, seed
    ) where {T}
    u0 = prob.u0
    @inbounds for c in 1:6
        uc = T(u0[c])
        for i in 1:n_particles
            xv_init[i, c] = uc
        end
    end
    return xv_init, nothing
end

function _init_particles!(
        xv_init::Matrix{T}, prob, prob_func, n_particles::Int, seed
    ) where {T}
    n_particles == 0 && return xv_init, nothing
    sim_seeds = _sim_seeds(seed, n_particles)
    if Threads.nthreads() == 1 || n_particles < 1000
        return _init_particles_local!(
            xv_init, nothing, prob, prob_func, 1:n_particles, sim_seeds, 1
        )
    end

    chunks = collect(index_chunks(1:n_particles; n = Threads.nthreads()))
    nchunks = length(chunks)
    xv_overrides = Vector{Union{Nothing, Matrix}}(nothing, nchunks)
    prop_overrides = Vector{Union{Nothing, Vector}}(nothing, nchunks)
    Threads.@threads for k in eachindex(chunks)
        xv_res, prop_res, _ = _init_particles_chunk!(
            xv_init, nothing, prob, prob_func, chunks[k], sim_seeds
        )
        xv_overrides[k] = xv_res
        prop_overrides[k] = prop_res
    end

    T_final = T
    for buf in xv_overrides
        buf === nothing && continue
        T_final = _promote_ad_type(T_final, eltype(buf))
    end
    has_props = false
    for pbuf in prop_overrides
        pbuf === nothing && continue
        has_props = true
        T_final = _promote_ad_type(T_final, _props_eltype(pbuf))
    end

    xv_out = if T_final !== T || any(!isnothing, xv_overrides)
        mat = Matrix{T_final}(undef, n_particles, 6)
        @inbounds for k in eachindex(chunks)
            irange = chunks[k]
            buf = xv_overrides[k]
            if buf === nothing
                for c in 1:6, i in irange
                    mat[i, c] = xv_init[i, c]
                end
            else
                _copy_override_chunk!(mat, buf, irange)
            end
        end
        mat
    else
        xv_init
    end

    props_out = if has_props
        base_prop = ParticleProps(T_final(prob.p.q2m), T_final(_default_mass(prob.p)))
        pvec = Vector{ParticleProps{T_final}}(undef, n_particles)
        @inbounds for k in eachindex(chunks)
            irange = chunks[k]
            pbuf = prop_overrides[k]
            if pbuf === nothing
                for i in irange
                    pvec[i] = base_prop
                end
            else
                for (idx, i) in enumerate(irange)
                    pr = pbuf[idx]
                    pvec[i] = ParticleProps{T_final}(
                        T_final(pr.q2m), T_final(pr.m), T_final(pr.weight), pr.species_id
                    )
                end
            end
        end
        pvec
    else
        nothing
    end

    return xv_out, props_out
end

@inline function _store_state!(::Nothing, traj, i, idx, y)
    traj[idx + 1] = y
    return idx + 1
end

@inline function _store_state!(raw_out::AbstractArray, traj, i, idx, y)
    @inbounds for c in 1:6
        raw_out[i, c, idx + 1] = y[c]
    end
    return idx + 1
end

@inline _has_isoutside(::typeof(ODE_DEFAULT_ISOUTOFDOMAIN)) = false
@inline _has_isoutside(::Nothing) = false
@inline _has_isoutside(::Any) = true

function _solve_cpu_chunk_unchecked!(
        sols, irange, xv_current, plan, dt, tspan,
        p_host, alg, nout, nt, save_start, save_end, save_everystep,
        saved_times, prob, ::Type{T}; raw_out = nothing
    ) where {T}
    nsave = length(plan.times)
    for (local_i, i) in enumerate(irange)
        traj = raw_out === nothing ? Vector{SVector{6, T}}(undef, nout) : nothing
        idx = 0
        r = SVector{3, T}(xv_current[i, 1], xv_current[i, 2], xv_current[i, 3])
        v = SVector{3, T}(xv_current[i, 4], xv_current[i, 5], xv_current[i, 6])
        p_i = _particle_params(p_host, i)

        if save_start
            idx = _store_state!(raw_out, traj, i, idx, vcat(r, v))
        end

        v_half = update_velocity_half(v, r, dt, tspan[1], p_i, alg)
        isave = 1
        r_prev = r
        v_half_prev = v_half
        t_prev = tspan[1]

        for it in 1:nt
            t_current = tspan[1] + it * dt
            r, v_half = advance_boris(v_half_prev, r_prev, dt, t_prev, p_i, alg)

            if use_saveat(plan)
                if isave <= nsave && saveat_reached(plan.times[isave], t_current, plan.dir)
                    v_prev = update_velocity_node(
                        v_half_prev, r_prev, dt, t_prev, p_i, alg
                    )
                    v_cur = update_velocity_node(v_half, r, dt, t_current, p_i, alg)
                    y_prev = vcat(r_prev, v_prev)
                    y_cur = vcat(r, v_cur)

                    while isave <= nsave &&
                            saveat_reached(plan.times[isave], t_current, plan.dir)
                        t_target = plan.times[isave]
                        idx = _store_state!(
                            raw_out, traj, i, idx,
                            saveat_interpolate(t_prev, y_prev, t_current, y_cur, t_target)
                        )
                        isave += 1
                    end
                end
            elseif save_everystep
                if it < nt || save_end
                    v_node = update_velocity_node(
                        v_half, r, dt, t_current, p_i, alg
                    )
                    idx = _store_state!(raw_out, traj, i, idx, vcat(r, v_node))
                end
            end

            r_prev = r
            v_half_prev = v_half
            t_prev = t_current
        end

        if save_end && (!use_saveat(plan) && !save_everystep)
            v_node = update_velocity_node(v_half, r, dt, tspan[2], p_i, alg)
            idx = _store_state!(raw_out, traj, i, idx, vcat(r, v_node))
        elseif save_end && use_saveat(plan) && idx < nout
            v_node = update_velocity_node(v_half, r, dt, tspan[2], p_i, alg)
            idx = _store_state!(raw_out, traj, i, idx, vcat(r, v_node))
        end

        if raw_out === nothing
            prob_i = _particle_solution_prob(prob, p_host, i)
            interp = LinearInterpolation(saved_times, traj)
            sols[local_i] = build_solution(
                prob_i, alg, saved_times, traj;
                interp, retcode = ReturnCode.Success, stats = nothing
            )
        end
    end
    return raw_out === nothing ? sols : raw_out
end

function _solve_cpu_chunk_checked!(
        sols, irange, xv_current, plan, dt, tspan,
        p_host, alg, nout, nt, save_start, save_end, save_everystep,
        saved_times, prob, ::Type{T};
        raw_out = nothing, isoutside, term_out = nothing, nout_out = nothing
    ) where {T}
    nsave = length(plan.times)
    for (local_i, i) in enumerate(irange)
        traj = raw_out === nothing ? Vector{SVector{6, T}}(undef, nout) : nothing
        idx = 0
        r = SVector{3, T}(xv_current[i, 1], xv_current[i, 2], xv_current[i, 3])
        v = SVector{3, T}(xv_current[i, 4], xv_current[i, 5], xv_current[i, 6])
        p_i = _particle_params(p_host, i)

        if save_start
            idx = _store_state!(raw_out, traj, i, idx, vcat(r, v))
        end

        v_half = update_velocity_half(v, r, dt, tspan[1], p_i, alg)
        isave = 1
        r_prev = r
        v_half_prev = v_half
        t_prev = tspan[1]
        rejected = 0

        for it in 1:nt
            t_current = tspan[1] + it * dt
            r, v_half = advance_boris(v_half_prev, r_prev, dt, t_prev, p_i, alg)

            v_node = update_velocity_node(v_half, r, dt, t_current, p_i, alg)
            if isoutside(vcat(r, v_node), p_i, t_current)
                r, v_half = r_prev, v_half_prev
                rejected = it
                break
            end

            if use_saveat(plan)
                if isave <= nsave && saveat_reached(plan.times[isave], t_current, plan.dir)
                    v_prev = update_velocity_node(
                        v_half_prev, r_prev, dt, t_prev, p_i, alg
                    )
                    v_cur = update_velocity_node(v_half, r, dt, t_current, p_i, alg)
                    y_prev = vcat(r_prev, v_prev)
                    y_cur = vcat(r, v_cur)

                    while isave <= nsave &&
                            saveat_reached(plan.times[isave], t_current, plan.dir)
                        t_target = plan.times[isave]
                        idx = _store_state!(
                            raw_out, traj, i, idx,
                            saveat_interpolate(t_prev, y_prev, t_current, y_cur, t_target)
                        )
                        isave += 1
                    end
                end
            elseif save_everystep
                if it < nt || save_end
                    idx = _store_state!(raw_out, traj, i, idx, vcat(r, v_node))
                end
            end

            r_prev = r
            v_half_prev = v_half
            t_prev = t_current
        end

        if rejected > 0 && term_out !== nothing
            @inbounds term_out[i] = rejected
        end

        t_end = rejected > 0 ? t_prev : tspan[2]
        fresh_end = rejected == 0 ||
            idx == 0 || plan.dir * (t_end - saved_times[idx]) > 0

        if save_end && (!use_saveat(plan) && !save_everystep) && fresh_end
            v_node = update_velocity_node(v_half, r, dt, t_end, p_i, alg)
            idx = _store_state!(raw_out, traj, i, idx, vcat(r, v_node))
        elseif save_end && use_saveat(plan) && idx < nout && fresh_end
            v_node = update_velocity_node(v_half, r, dt, t_end, p_i, alg)
            idx = _store_state!(raw_out, traj, i, idx, vcat(r, v_node))
        end

        if rejected > 0 && nout_out !== nothing
            @inbounds nout_out[i] = idx
        end

        if raw_out === nothing
            prob_i = _particle_solution_prob(prob, p_host, i)
            t_vec = saved_times
            traj_vec = traj
            retcode = ReturnCode.Success
            if rejected > 0
                retcode = ReturnCode.Terminated
                t_vec = saved_times[1:idx]
                traj_vec = traj[1:idx]
                if save_end && !isempty(t_vec)
                    t_vec[end] = t_end
                end
            end
            interp = LinearInterpolation(t_vec, traj_vec)
            sols[local_i] = build_solution(
                prob_i, alg, t_vec, traj_vec; interp, retcode, stats = nothing
            )
        end
    end
    return raw_out === nothing ? sols : raw_out
end

"""
    _solve_cpu_chunk!(sols, irange, xv_current, plan, dt, tspan, p_host, alg, nout, nt,
        save_start, save_end, save_everystep, saved_times, prob, T; raw_out = nothing,
        isoutside = ODE_DEFAULT_ISOUTOFDOMAIN, term_out = nothing, nout_out = nothing)

Advance every particle in `irange` on the host. When no out-of-domain callback is provided,
the fast unchecked path runs without any boundary overhead.
"""
function _solve_cpu_chunk!(
        sols, irange, xv_current, plan, dt, tspan,
        p_host, alg, nout, nt, save_start, save_end, save_everystep,
        saved_times, prob, ::Type{T};
        raw_out = nothing, isoutside::F = ODE_DEFAULT_ISOUTOFDOMAIN,
        term_out = nothing, nout_out = nothing
    ) where {T, F}
    if _has_isoutside(isoutside)
        return _solve_cpu_chunk_checked!(
            sols, irange, xv_current, plan, dt, tspan,
            p_host, alg, nout, nt, save_start, save_end, save_everystep,
            saved_times, prob, T; raw_out, isoutside, term_out, nout_out
        )
    else
        return _solve_cpu_chunk_unchecked!(
            sols, irange, xv_current, plan, dt, tspan,
            p_host, alg, nout, nt, save_start, save_end, save_everystep,
            saved_times, prob, T; raw_out
        )
    end
end

"""
    _solve_raw!(backend, xv_current, xv_init, irange; dt, tspan, plan, workgroup_size,
        p_gpu, p_host, alg, nout, nt, save_start, save_end, save_everystep, prob)

Advance the ensemble and return `(; u, t, terminated)`, where `u` is a `(N, 6, nout)`
array of saved states and `t` the matching times. This is the path `raw_output = true`
takes: building one `ODESolution` per particle dominates the host cost of large
ensembles, and the saved values, including `saveat` interpolation, are identical to
the solution path.

The returned `terminated` flags which traces stopped early because they left the domain.
Their trailing slots hold the last state inside the domain, since `t` is shared by the
whole ensemble and cannot be shortened per particle.
"""
function _solve_raw!(
        ::Val{DeviceOut}, backend::Backend, xv_current, xv_init, irange;
        dt, tspan, plan, workgroup_size, p_gpu, p_host, alg, nout, nt,
        save_start, save_end, save_everystep, prob, pin::Bool = false,
        isoutside::F = ODE_DEFAULT_ISOUTOFDOMAIN
    ) where {DeviceOut, F}
    T = eltype(xv_current)
    n_total = size(xv_current, 1)
    offset = irange.start - 1
    n_particles = length(irange)
    check = _has_isoutside(isoutside)
    isoutside_gpu = check ? adapt_field_to_gpu(isoutside, backend) : nothing
    time_type = typeof(tspan[1] + dt)
    saved_times = _build_saved_times(
        tspan, dt, nt, plan, save_start, save_end, save_everystep, time_type
    )
    dense = use_saveat(plan) || save_everystep
    # With exactly one saved state per particle nothing has to be copied: the final
    # state already lives in `xv_current`, so `u` can alias it.
    alias = !dense && !save_start && nout == 1

    if backend isa CPU
        u_cpu = alias ? reshape(xv_current, n_total, 6, 1) : zeros(T, n_total, 6, nout)
        status = check ? zeros(Int, n_total) : nothing
        nout_out = check ? zeros(Int, n_total) : nothing
        chunks = if Threads.nthreads() > 1 && n_particles > 16
            index_chunks(irange; n = Threads.nthreads())
        else
            [irange]
        end
        Threads.@threads for chunk in chunks
            _solve_cpu_chunk!(
                nothing, chunk, xv_current, plan, dt, tspan,
                p_host, alg, nout, nt, save_start, save_end, save_everystep,
                saved_times, prob, T; raw_out = u_cpu, isoutside,
                term_out = status, nout_out
            )
        end
        _freeze_trailing!(u_cpu, status, nout_out, nout)
        return (; u = u_cpu, t = saved_times, terminated = _terminated_flags(status, n_total))
    end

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
        synchronize_target = backend
        _sync(synchronize_target)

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

function _copy_matrix_to_host(a::AbstractMatrix{T}) where {T}
    host = Matrix{T}(undef, size(a))
    copyto!(host, a)
    return host
end

"""
    _copy_to_host(status, n) -> Union{Nothing, Vector{Int}}

Bring a device-side status array back to the host, or `nothing` when no boundary
check was active.
"""
_copy_to_host(::Nothing, ::Int) = nothing
_copy_to_host(status, n::Int, check::Bool) = check ? _copy_to_host(status, n) : nothing

function _copy_to_host(status::AbstractArray, n::Int)
    host = Vector{Int}(undef, n)
    copyto!(host, status)
    return host
end

@inline function _copy_column!(out, src, irange, j)
    @inbounds for i in irange
        for c in 1:6
            out[i, c, j] = src[i, c]
        end
    end
    return out
end

function _solve_kernel_serial(
        prob, backend::Backend, irange;
        dt, tspan = prob.tspan, plan, save_start::Bool,
        save_end::Bool, save_everystep::Bool, workgroup_size::Int,
        xv_current, xv_init, is_cpu_accessible::Bool,
        p_gpu, p_host, alg, nout::Int, nt::Int,
        pin::Bool = false, isoutside::F = ODE_DEFAULT_ISOUTOFDOMAIN
    ) where {F}
    T = eltype(xv_current)
    n_particles = length(irange)
    offset = irange.start - 1
    check = _has_isoutside(isoutside)
    isoutside_gpu = check ? adapt_field_to_gpu(isoutside, backend) : nothing
    time_type = typeof(tspan[1] + dt)
    saved_times = _build_saved_times(
        tspan, dt, nt, plan, save_start, save_end, save_everystep, time_type
    )

    prob_sample = isempty(irange) ? prob : _particle_solution_prob(prob, p_host, first(irange))
    sols = Vector{
        typeof(build_solution(prob_sample, alg, saved_times, [SVector{6, T}(prob.u0)])),
    }(undef, n_particles)

    if backend isa CPU
        return _solve_cpu_chunk!(
            sols, irange, xv_current, plan, dt, tspan,
            p_host, alg, nout, nt, save_start, save_end, save_everystep,
            saved_times, prob, T; isoutside
        )
    end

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

@inline _promote_ad_val(::Type{T}, x::Union{AbstractFloat, Integer}) where {T} = T(x)
@inline _promote_ad_val(::Type{T}, x) where {T} = promote_type(T, typeof(x))(x)

function _count_saved_points(
        nt::Int, plan, save_start::Bool, save_end::Bool, save_everystep::Bool
    )
    nout = save_start ? 1 : 0
    if use_saveat(plan)
        nout += length(plan.times) + (save_end ? 1 : 0)
    elseif save_everystep
        last_is_step = nt > 0
        nout += nt
        if !save_end && last_is_step
            nout -= 1
        end
        if save_end && !last_is_step
            nout += 1
        end
    elseif save_end
        nout += 1
    end
    return nout
end

@inline function _field_elem_zero(v, z::Z) where {Z}
    ET = eltype(v)
    if isconcretetype(ET) && ET <: Number
        return zero(ET)
    end
    acc = z
    @inbounds for x in v
        acc = acc + zero(x)
    end
    return acc
end

@noinline function _probe_field_zero(p, r, t, z)
    E_probe, B_probe = eval_fields(p.E, p.B, r, t)
    acc = _field_elem_zero(E_probe, z) + _field_elem_zero(B_probe, z)
    a_probe = _eval_ext_accel(p, r, t)
    a_probe !== nothing && (acc += _field_elem_zero(a_probe, z))
    return acc
end

function _probe_dynamic_particles_type(::Type{T}, p, xv_init, t0, n::Int) where {T}
    T_res = T
    z = zero(T)
    @inbounds for i in 2:n
        r_i = SVector(xv_init[i, 1], xv_init[i, 2], xv_init[i, 3])
        pz = _probe_field_zero(p, r_i, t0, z)
        T_res = _promote_ad_type(T_res, typeof(pz))
    end
    return T_res
end

@inline function _prepare_ensemble_solve(
        prob, prob_func, backend::Backend, trajectories::Int, dt::Real,
        saveat, save_start::Bool, save_end::Bool, save_everystep::Bool, maxiters::Int;
        seed = nothing, u0 = nothing, props = nothing, pin::Bool = false
    )
    (; tspan, p) = prob
    prob_u0 = prob.u0
    n_particles = trajectories

    if props !== nothing && length(props) != n_particles
        throw(
            DimensionMismatch(
                "props length $(length(props)) must match trajectories $n_particles."
            )
        )
    end

    T = float(eltype(prob_u0))
    T = _promote_ad_type(T, typeof(p.q2m))
    T = _promote_ad_type(T, typeof(dt))
    c = _speed_of_light(p)
    if c !== nothing
        T = _promote_ad_type(T, typeof(c))
    end
    T = _promote_ad_type(T, typeof(tspan[1]))
    T = _promote_ad_type(T, typeof(tspan[2]))
    if u0 !== nothing
        T = _promote_ad_type(T, eltype(u0))
    end
    if props !== nothing
        T = _promote_ad_type(T, _props_eltype(props))
    end

    dt_T = _promote_ad_val(T, dt)
    tspan_T = (_promote_ad_val(T, tspan[1]), _promote_ad_val(T, tspan[2]))

    dt_val = SciMLBase.value(dt_T)
    t0_val = SciMLBase.value(tspan_T[1])
    t1_val = SciMLBase.value(tspan_T[2])
    timescale = max(abs(t0_val), abs(t1_val), abs(t1_val - t0_val))
    min_dt = 10 * eps(typeof(dt_val)) * timescale
    if abs(dt_val) < min_dt
        throw(
            ArgumentError(
                "time step dt is too small, violating min_dt = 10 * eps(typeof(dt))"
            )
        )
    end

    ttotal_val = t1_val - t0_val
    nt = round(Int, abs(ttotal_val / dt_val))

    if nt > maxiters
        throw(ArgumentError("number of iterations nt ($nt) exceeds maxiters ($maxiters)"))
    end

    xv_init, props_init = if u0 !== nothing
        # One bulk copy instead of one `prob_func` (and one `remake`) per particle.
        size(u0) == (n_particles, 6) ||
            throw(ArgumentError("u0 must be a $n_particles x 6 matrix"))
        xv_mat = if !(backend isa CPU) && _is_on_backend(u0, backend)
            eltype(u0) === T ? u0 : T.(u0)
        else
            u0 isa Matrix{T} ? u0 : Matrix{T}(u0)
        end
        (xv_mat, props)
    else
        buf = zeros(T, n_particles, 6)
        xv_res, props_res = _init_particles!(buf, prob, prob_func, n_particles, seed)
        (xv_res, props === nothing ? props_res : props)
    end

    T_cur = _static_ad_type(eltype(xv_init), typeof(p))
    if T_cur !== eltype(xv_init)
        xv_init = xv_init isa Array ? Matrix{T_cur}(xv_init) : T_cur.(xv_init)
    end
    if T_cur !== T
        dt_T = _promote_ad_val(T_cur, dt)
        tspan_T = (_promote_ad_val(T_cur, tspan[1]), _promote_ad_val(T_cur, tspan[2]))
    end

    r_probe = if n_particles > 0
        if xv_init isa Array
            @inbounds SVector(xv_init[1, 1], xv_init[1, 2], xv_init[1, 3])
        else
            r_h = Array(@view xv_init[1:1, 1:3])
            @inbounds SVector(r_h[1], r_h[2], r_h[3])
        end
    else
        SVector(prob_u0[1], prob_u0[2], prob_u0[3])
    end
    probe_zero = _probe_field_zero(p, r_probe, tspan_T[1], zero(T_cur))
    T_final = _promote_ad_type(T_cur, typeof(probe_zero))
    if _has_dynamic_field(typeof(p)) && n_particles > 1 && xv_init isa Array
        T_final = _probe_dynamic_particles_type(T_final, p, xv_init, tspan_T[1], n_particles)
    end

    if T_final !== T_cur
        dt_T = _promote_ad_val(T_final, dt)
        tspan_T = (_promote_ad_val(T_final, tspan[1]), _promote_ad_val(T_final, tspan[2]))
        xv_init = xv_init isa Array ? Matrix{T_final}(xv_init) : T_final.(xv_init)
    end
    T = T_final
    pin && !(backend isa CPU) && xv_init isa Array && _pin_array!(backend, xv_init)

    p_gpu = adapt_params(p, backend)
    p_host = p

    props_dev = if props_init === nothing || backend isa CPU
        props_init
    elseif _is_on_backend(props_init, backend)
        props_init
    else
        Adapt.adapt(backend, props_init)
    end

    xv_current = if backend isa CPU
        if u0 !== nothing && xv_init === u0
            copy(xv_init)
        elseif !(xv_init isa Array)
            copy(xv_init)
        else
            xv_init
        end
    elseif _is_on_backend(xv_init, backend)
        copy(xv_init)
    else
        dev = KA.zeros(backend, T, n_particles, 6)
        copyto!(dev, xv_init)
        dev
    end
    is_cpu_accessible = xv_current isa Array

    time_type = typeof(tspan_T[1] + dt_T)
    plan = SavingPlan(saveat, tspan_T, time_type)
    nout = _count_saved_points(nt, plan, save_start, save_end, save_everystep)

    return (;
        nt, nout, xv_current, xv_init, is_cpu_accessible,
        p_gpu, p_host, props_host = props_init, props_dev,
        tspan = tspan_T, u0 = prob_u0, dt_T, plan,
    )
end

function _execute_ensemble_kernel(
        ::Val{Raw}, ::Val{DeviceOut}, base_prob, prob_func, alg::AbstractBoris,
        ens::EnsembleKernel;
        dt::Real, trajectories::Int = 1,
        saveat = (),
        save_start::Bool = true, save_end::Bool = true, save_everystep::Bool = true,
        maxiters::Int = 1_000_000,
        seed = nothing,
        u0 = nothing,
        props = nothing,
        pin::Union{Nothing, Bool} = nothing,
        isoutside::F = ODE_DEFAULT_ISOUTOFDOMAIN
    ) where {Raw, DeviceOut, F}
    if SciMLBase.isadaptive(alg)
        throw(
            ArgumentError(
                "$alg has no GPU path, because it chooses its own time step. " *
                    "Solve it on the CPU, `solve(prob, alg)`, or pick one of " *
                    "Boris() and MultistepBoris{N}(; n)."
            )
        )
    end

    backend = ens.backend
    workgroup_size = ens.workgroup_size
    effective_pin = _should_pin(
        backend, pin !== nothing ? pin : ens.pin, Raw && !DeviceOut, trajectories
    )

    (;
        nt, nout, xv_current, xv_init, is_cpu_accessible,
        p_gpu, p_host, props_host, props_dev, tspan, dt_T, plan,
    ) = _prepare_ensemble_solve(
        base_prob, prob_func, backend, trajectories, dt, saveat,
        save_start, save_end, save_everystep, maxiters;
        seed, u0, props, pin = effective_pin
    )
    return _dispatch_ensemble_solve(
        Val(Raw), Val(DeviceOut), base_prob, alg, backend, workgroup_size,
        effective_pin, trajectories, nt, nout, xv_current, xv_init,
        is_cpu_accessible, _wrap_props(p_gpu, props_dev),
        _wrap_props(p_host, props_host), tspan, dt_T, plan,
        save_start, save_end, save_everystep, isoutside
    )
end

function _dispatch_ensemble_solve(
        ::Val{Raw}, ::Val{DeviceOut}, base_prob, alg, backend, workgroup_size,
        effective_pin, trajectories, nt, nout, xv_current, xv_init,
        is_cpu_accessible, p_gpu, p_host, tspan, dt_T, plan,
        save_start, save_end, save_everystep, isoutside::F
    ) where {Raw, DeviceOut, F}
    T = eltype(xv_current)
    time_type = typeof(tspan[1] + dt_T)

    t0 = time_ns()

    sols = if Raw
        _solve_raw!(
            Val(DeviceOut), backend, xv_current, xv_init, 1:trajectories;
            dt = dt_T, tspan, plan, workgroup_size, p_gpu, p_host, alg,
            nout, nt, save_start, save_end, save_everystep, prob = base_prob,
            pin = effective_pin, isoutside
        )
    else
        p_host_cpu = (p_host isa PerParticleParams && !(p_host.props isa Array)) ?
            PerParticleParams(p_host.base, Array(p_host.props)) : p_host
        if backend isa CPU && Threads.nthreads() > 1 && trajectories > 16
            saved_times = _build_saved_times(
                tspan, dt_T, nt, plan, save_start, save_end, save_everystep, time_type
            )
            prob_sample = trajectories > 0 ?
                _particle_solution_prob(base_prob, p_host_cpu, 1) : base_prob
            sample_sol = build_solution(
                prob_sample, alg, saved_times, [SVector{6, T}(base_prob.u0)]
            )
            res_sols = Vector{typeof(sample_sol)}(undef, trajectories)

            chunks = index_chunks(1:trajectories; n = Threads.nthreads())
            Threads.@threads for irange in chunks
                chunk_sols = _solve_kernel_serial(
                    base_prob, backend, irange;
                    dt = dt_T, tspan, plan, save_start, save_end, save_everystep,
                    workgroup_size,
                    xv_current, xv_init, is_cpu_accessible,
                    p_gpu, p_host = p_host_cpu, alg, nout, nt, pin = effective_pin, isoutside
                )
                for (local_i, i) in enumerate(irange)
                    res_sols[i] = chunk_sols[local_i]
                end
            end
            res_sols
        else
            _solve_kernel_serial(
                base_prob, backend, 1:trajectories;
                dt = dt_T, tspan, plan, save_start, save_end, save_everystep, workgroup_size,
                xv_current, xv_init, is_cpu_accessible,
                p_gpu, p_host = p_host_cpu, alg, nout, nt, pin = effective_pin, isoutside
            )
        end
    end

    elapsed_time = (time_ns() - t0) * 1.0e-9

    return sols, elapsed_time
end

"""
    solve(
        prob, alg, backend;
        trajectories, dt, u0 = nothing, props = nothing,
        raw_output = false, device_output = false
    )

Trace an ensemble on a hardware backend.

  - `u0`: a `(trajectories, 6)` matrix of initial states (host or already resident on
    `backend`). When given, `prob_func` is skipped entirely, which avoids one problem copy
    per particle.
  - `props`: optional length-`trajectories` vector of [`ParticleProps`](@ref) (host or on
    `backend`) overriding `q2m` and `m` per particle for multi-species runs.
  - `raw_output`: return a NamedTuple `(; u, t, terminated)` instead of an
    `EnsembleSolution`, where `u` is a `(trajectories, 6, nout)` array of the saved
    states and `t` the matching times. No `ODESolution` is built, which is what makes
    large ensembles affordable. `terminated` flags the traces that stopped early
    because they left the domain, whose trailing states are the last inside it.
  - `device_output`: when `true` alongside `raw_output = true`, keep `u` and
    `terminated` on `backend` without copying them back to host memory.
  - `isoutside`: boundary check `(u, p, t)`. A step that ends outside the domain is
    rolled back and the trace stops at the last state inside it, reported with
    `ReturnCode.Terminated`. On a device the check runs inside the kernel, with the
    parameter container the device fields use.
"""
function SciMLBase.__solve(
        eprob::SciMLBase.AbstractEnsembleProblem, alg::AbstractBoris, ens::EnsembleKernel;
        dt::Real, trajectories::Int = 1,
        saveat = (),
        save_start::Bool = true, save_end::Bool = true, save_everystep::Bool = true,
        maxiters::Int = 1_000_000,
        seed = nothing,
        u0 = nothing,
        props = nothing,
        raw_output::Bool = false,
        device_output::Bool = false,
        pin::Union{Nothing, Bool} = nothing,
        isoutside::F = ODE_DEFAULT_ISOUTOFDOMAIN,
        kwargs...
    ) where {F}
    if device_output && !raw_output
        throw(ArgumentError("device_output = true requires raw_output = true."))
    end

    base_prob = eprob.prob
    prob_func = eprob.prob_func
    output_func = eprob.output_func
    reduction = eprob.reduction

    if raw_output
        sols, _ = if device_output
            _execute_ensemble_kernel(
                Val(true), Val(true), base_prob, prob_func, alg, ens;
                dt, trajectories, saveat, save_start, save_end,
                save_everystep, maxiters, seed, u0, props, pin, isoutside
            )
        else
            _execute_ensemble_kernel(
                Val(true), Val(false), base_prob, prob_func, alg, ens;
                dt, trajectories, saveat, save_start, save_end,
                save_everystep, maxiters, seed, u0, props, pin, isoutside
            )
        end
        return sols
    end

    sols, elapsed_time = _execute_ensemble_kernel(
        Val(false), Val(false), base_prob, prob_func, alg, ens;
        dt, trajectories, saveat, save_start, save_end,
        save_everystep, maxiters, seed, u0, props, pin, isoutside
    )

    final_sols = if output_func !== SciMLBase.DEFAULT_OUTPUT_FUNC
        # States are initialized by now, so `ctx.rng` restarts from the trajectory's seed
        # instead of continuing the stream `prob_func` drew from.
        sim_seeds = _sim_seeds(seed, trajectories)
        first_out, rerun = output_func(sols[1], _ensemble_context(1, sim_seeds))
        if rerun
            throw(
                ArgumentError("rerun from output_func is not supported in EnsembleKernel")
            )
        end
        transformed = Vector{typeof(first_out)}(undef, length(sols))
        transformed[1] = first_out
        for i in 2:length(sols)
            out, rerun = output_func(sols[i], _ensemble_context(i, sim_seeds))
            if rerun
                throw(
                    ArgumentError(
                        "rerun from output_func is not supported in EnsembleKernel"
                    )
                )
            end
            transformed[i] = out
        end
        transformed
    else
        sols
    end

    if reduction !== SciMLBase.DEFAULT_REDUCTION
        u, _ = reduction(nothing, final_sols, 1:trajectories)
        return EnsembleSolution(u, elapsed_time, true)
    end

    return EnsembleSolution(final_sols, elapsed_time, true)
end

function SciMLBase.solve(
        eprob::SciMLBase.EnsembleProblem, alg::AbstractBoris, ens::EnsembleKernel;
        kwargs...
    )
    return SciMLBase.__solve(eprob, alg, ens; kwargs...)
end

function SciMLBase.solve(
        eprob::SciMLBase.AbstractEnsembleProblem, alg::AbstractBoris, ens::EnsembleKernel;
        kwargs...
    )
    return SciMLBase.__solve(eprob, alg, ens; kwargs...)
end

function SciMLBase.solve(
        prob::AbstractODEProblem, alg::AbstractBoris, ens::EnsembleKernel;
        trajectories::Int = 1, kwargs...
    )
    prob_func = hasproperty(prob, :prob_func) ? prob.prob_func : ((p, ctx) -> p)
    eprob = EnsembleProblem(prob; prob_func)
    return SciMLBase.__solve(eprob, alg, ens; trajectories, kwargs...)
end

# Backward compatibility overloads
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
