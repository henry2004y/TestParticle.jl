@inline @muladd function _trace_boris_unchecked(
        r0, v0, p, dt, t0, nt::Integer, alg::AbstractBoris = Boris()
    )
    r_init = SVector{3}(r0[1], r0[2], r0[3])
    v_init = SVector{3}(v0[1], v0[2], v0[3])
    nt == 0 && return (r_init, v_init)

    v_half = update_velocity_half(v_init, r_init, dt, t0, p, alg)
    T_r = promote_type(eltype(r_init), eltype(v_half), typeof(dt))
    r = SVector{3, T_r}(r_init)
    for it in 1:nt
        t = t0 + (it - 1) * dt
        r, v_half = advance_boris(v_half, r, dt, t, p, alg)
    end
    t_end = t0 + nt * dt
    v_end = update_velocity_node(v_half, r, dt, t_end, p, alg)
    return (r, v_end)
end

"""
    trace_boris(r0, v0, p, dt, t0, nt, alg = Boris()) -> (r, v)

Advance a single particle from `(r0, v0)` at time `t0` for `nt` fixed steps of size `dt`
using algorithm `alg`, returning the final `(r, v)` without constructing an `ODEIntegrator`
or allocating trajectory storage.
"""
@muladd function trace_boris(
        r0, v0, p, dt, t0, nt::Integer, alg::AbstractBoris = Boris()
    )
    nt >= 0 || throw(ArgumentError("nt must be non-negative; got $nt."))
    return _trace_boris_unchecked(r0, v0, p, dt, t0, nt, alg)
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

"""
    trace_boris!(
        xv_out, xv_in, p, dt, t0, nt, alg = Boris();
        props = nothing, backend = KA.get_backend(xv_in), workgroup_size = 256
    )

Advance a batch of `N` particles stored in `(N, 6)` matrix `xv_in` for `nt` fixed steps of
size `dt`, writing final `(r, v)` states into `xv_out`. Aliasing `xv_out === xv_in` is
supported. Optional `props` supplies per-particle [`ParticleProps`](@ref) of length `N`.
"""
function trace_boris!(
        xv_out::AbstractMatrix, xv_in::AbstractMatrix, p, dt, t0, nt::Integer,
        alg::AbstractBoris = Boris();
        props = nothing, backend::Backend = KA.get_backend(xv_in), workgroup_size::Int = 256
    )
    nt >= 0 || throw(ArgumentError("nt must be non-negative; got $nt."))
    size(xv_in, 2) == 6 ||
        throw(DimensionMismatch("xv_in must have 6 columns; got size $(size(xv_in))."))
    size(xv_out) == size(xv_in) ||
        throw(
        DimensionMismatch(
            "xv_out size $(size(xv_out)) must match xv_in size $(size(xv_in))."
        )
    )
    n = size(xv_in, 1)
    if props !== nothing && length(props) != n
        throw(
            DimensionMismatch(
                "props length $(length(props)) must match particle count $n."
            )
        )
    end
    n == 0 && return xv_out

    if backend isa CPU
        p_eff = _wrap_props(p, props)
        @inbounds for i in axes(xv_in, 1)
            r0 = SVector(xv_in[i, 1], xv_in[i, 2], xv_in[i, 3])
            v0 = SVector(xv_in[i, 4], xv_in[i, 5], xv_in[i, 6])
            p_i = _particle_params(p_eff, i)
            r, v = trace_boris(r0, v0, p_i, dt, t0, nt, alg)
            xv_out[i, 1] = r[1]
            xv_out[i, 2] = r[2]
            xv_out[i, 3] = r[3]
            xv_out[i, 4] = v[1]
            xv_out[i, 5] = v[2]
            xv_out[i, 6] = v[3]
        end
    else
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
    end
    return xv_out
end

"""
    trace_boris_checkpointed(r0, v0, p, dt, t0, nt, alg = Boris(); scheme = ...)

Checkpointed variant of [`trace_boris`](@ref) for reverse-mode AD with `Enzyme` and
`Checkpointing`. Requires both `Checkpointing` and `Enzyme` to be loaded.
"""
function trace_boris_checkpointed end
