module TestParticleKernelAbstractionsExt

using TestParticle
import TestParticle: GuidingCenter, RelativisticGuidingCenter, _trace_gc, _speed_of_light,
    AbstractField, Field, ZeroField, PerpField, FieldInterpolator, FieldInterpolator1D,
    FieldInterpolator2D, SphericalFieldInterpolator, GPUGridSlab,
    _to_gpu_grid, _project_perp,
    EnergyHistogram, VDFHistogram, energy_bin, vdf_bin, _kinetic_energy,
    accumulate_energy!, accumulate_vdf!, trace_gc_kernel!,
    ODE_DEFAULT_ISOUTOFDOMAIN

using KernelAbstractions: @kernel, @index, @Const, @atomic, synchronize, get_backend,
    Backend, CPU
import KernelAbstractions as KA
import Adapt
using StaticArrays: SVector
using MuladdMacro: @muladd

@inline function _sync(backend::B) where {B <: Backend}
    nameof(B) === :JLBackend && return nothing
    return synchronize(backend)
end

# --- Field Adaptation for Guiding-Center Device Kernels ---

_adapt_gc_field(f, ::CPU) = f
_adapt_gc_field(f::ZeroField, ::CPU) = f
_adapt_gc_field(f::ZeroField, ::Backend) = f
_adapt_gc_field(s::GPUGridSlab, ::CPU) = s
_adapt_gc_field(s::GPUGridSlab, backend::Backend) = Adapt.adapt(backend, s)

function _adapt_gc_field(f::Field, backend::Backend)
    backend isa CPU && return f
    raw = f.field_function
    adapted = raw isa Union{
            FieldInterpolator, FieldInterpolator1D,
            FieldInterpolator2D, SphericalFieldInterpolator,
        } ? _to_gpu_grid(raw, backend) : Adapt.adapt(backend, raw)
    return Field{TestParticle.is_time_dependent(f), typeof(adapted)}(adapted)
end

function _adapt_gc_field(
        fi::Union{
            FieldInterpolator, FieldInterpolator1D,
            FieldInterpolator2D, SphericalFieldInterpolator,
        },
        backend::Backend
    )
    backend isa CPU && return fi
    return _to_gpu_grid(fi, backend)
end

function _adapt_gc_field(pf::PerpField, backend::Backend)
    backend isa CPU && return pf
    E_gpu = _adapt_gc_field(pf.E, backend)
    B_gpu = _adapt_gc_field(pf.B, backend)
    return PerpField{TestParticle.is_time_dependent(pf), typeof(E_gpu), typeof(B_gpu)}(
        E_gpu, B_gpu
    )
end

_adapt_gc_field(f, backend::Backend) = Adapt.adapt(backend, f)

_adapt_gc_params(p, ::CPU) = p
function _adapt_gc_params(p, backend::Backend)
    B = _adapt_gc_field(p.B, backend)
    E = _adapt_gc_field(p.E, backend)
    q = p.q
    q2m = p.q2m
    return hasproperty(p, :c) ? (; q, q2m, E, B, c = p.c) : (; q, q2m, E, B)
end

# --- Fixed-Step RK4 Guiding-Center Kernel ---

@inline @muladd function _rk4_gc_step(y::SVector{5, T}, model, p, t, dt) where {T}
    dt_T = T(dt)
    half_dt = T(0.5) * dt_T
    k1 = _trace_gc(y, model, p, t)
    k2 = _trace_gc(y + half_dt * k1, model, p, t + half_dt)
    k3 = _trace_gc(y + half_dt * k2, model, p, t + half_dt)
    k4 = _trace_gc(y + dt_T * k3, model, p, t + dt_T)
    return y + (dt_T / T(6)) * (k1 + 2 * k2 + 2 * k3 + k4)
end

@kernel function _gc_rk4_kernel!(
        y_out, @Const(y_in), model, p, @Const(dt), @Const(t0), @Const(nt)
    )
    i = @index(Global)
    @inbounds y = SVector(
        y_in[i, 1], y_in[i, 2], y_in[i, 3], y_in[i, 4], y_in[i, 5]
    )
    for it in 1:nt
        t = t0 + (it - 1) * dt
        y = _rk4_gc_step(y, model, p, t, dt)
    end
    @inbounds begin
        y_out[i, 1] = y[1]
        y_out[i, 2] = y[2]
        y_out[i, 3] = y[3]
        y_out[i, 4] = y[4]
        y_out[i, 5] = y[5]
    end
end

@kernel function _gc_rk4_checked_kernel!(
        y_out, @Const(y_in), model, p, @Const(dt), @Const(t0), @Const(nt),
        @Const(isoutside), status
    )
    i = @index(Global)
    @inbounds y = SVector(
        y_in[i, 1], y_in[i, 2], y_in[i, 3], y_in[i, 4], y_in[i, 5]
    )
    rejected = 0
    for it in 1:nt
        t = t0 + (it - 1) * dt
        y_next = _rk4_gc_step(y, model, p, t, dt)
        t_next = t0 + it * dt
        if isoutside(y_next, p, t_next)
            rejected = it
            break
        end
        y = y_next
    end
    if rejected > 0
        @inbounds status[i] = rejected
    end
    @inbounds begin
        y_out[i, 1] = y[1]
        y_out[i, 2] = y[2]
        y_out[i, 3] = y[3]
        y_out[i, 4] = y[4]
        y_out[i, 5] = y[5]
    end
end

function TestParticle.trace_gc_kernel!(
        y_out::AbstractMatrix, y_in::AbstractMatrix, p, dt::Real, t0::Real, nt::Integer,
        model::Union{GuidingCenter, RelativisticGuidingCenter} = GuidingCenter();
        isoutside = ODE_DEFAULT_ISOUTOFDOMAIN,
        status::Union{Nothing, AbstractVector} = nothing,
        backend::Backend = get_backend(y_in),
        workgroup_size::Int = 256
    )
    nt >= 0 || throw(ArgumentError("nt must be non-negative; got $nt."))
    size(y_in, 2) == 5 ||
        throw(DimensionMismatch("y_in must have 5 columns; got size $(size(y_in))."))
    size(y_out) == size(y_in) ||
        throw(
        DimensionMismatch(
            "y_out size $(size(y_out)) must match y_in size $(size(y_in))."
        )
    )
    if hasproperty(p, :F) && !(p.F isa ZeroField)
        throw(ArgumentError("Guiding-center kernels do not support external force `F`."))
    end
    n = size(y_in, 1)
    if status !== nothing && length(status) != n
        throw(
            DimensionMismatch(
                "status length $(length(status)) must match particle count $n."
            )
        )
    end
    n == 0 && return y_out

    p_dev = _adapt_gc_params(p, backend)
    has_check = isoutside !== ODE_DEFAULT_ISOUTOFDOMAIN && isoutside !== nothing

    if has_check
        isoutside_dev = _adapt_gc_field(isoutside, backend)
        status_dev = status === nothing ? KA.zeros(backend, Int32, n) : status
        if status !== nothing
            fill!(status_dev, zero(eltype(status_dev)))
        end
        if backend isa CPU
            @inbounds for i in axes(y_in, 1)
                y = SVector(y_in[i, 1], y_in[i, 2], y_in[i, 3], y_in[i, 4], y_in[i, 5])
                rejected = 0
                for it in 1:nt
                    t = t0 + (it - 1) * dt
                    y_next = _rk4_gc_step(y, model, p_dev, t, dt)
                    t_next = t0 + it * dt
                    if isoutside_dev(y_next, p_dev, t_next)
                        rejected = it
                        break
                    end
                    y = y_next
                end
                if rejected > 0
                    status_dev[i] = rejected
                end
                y_out[i, 1] = y[1]
                y_out[i, 2] = y[2]
                y_out[i, 3] = y[3]
                y_out[i, 4] = y[4]
                y_out[i, 5] = y[5]
            end
        else
            kernel! = _gc_rk4_checked_kernel!(backend, workgroup_size)
            kernel!(y_out, y_in, model, p_dev, dt, t0, nt, isoutside_dev, status_dev; ndrange = n)
            _sync(backend)
        end
    else
        if backend isa CPU
            @inbounds for i in axes(y_in, 1)
                y = SVector(y_in[i, 1], y_in[i, 2], y_in[i, 3], y_in[i, 4], y_in[i, 5])
                for it in 1:nt
                    t = t0 + (it - 1) * dt
                    y = _rk4_gc_step(y, model, p_dev, t, dt)
                end
                y_out[i, 1] = y[1]
                y_out[i, 2] = y[2]
                y_out[i, 3] = y[3]
                y_out[i, 4] = y[4]
                y_out[i, 5] = y[5]
            end
        else
            kernel! = _gc_rk4_kernel!(backend, workgroup_size)
            kernel!(y_out, y_in, model, p_dev, dt, t0, nt; ndrange = n)
            _sync(backend)
        end
    end
    return y_out
end

# --- Device Histogram Accumulators ---

@inline _supports_ka_atomic(::CPU) = false
@inline _supports_ka_atomic(b::Backend) = nameof(typeof(b)) !== :JLBackend

@kernel function _energy_hist_atomic_kernel!(
        counts, @Const(xv), @Const(h_emin), @Const(h_inv_de), @Const(nbins),
        @Const(log_scale), @Const(m), @Const(c), @Const(weights)
    )
    i = @index(Global)
    W = eltype(counts)
    @inbounds v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
    E = _kinetic_energy(v, m, c)
    h = EnergyHistogram(counts, h_emin, h_inv_de, nbins, log_scale)
    b = energy_bin(h, E)
    if b > 0
        w = weights === nothing ? one(W) : @inbounds(W(weights[i]))
        @atomic counts[b] += w
    end
end

@kernel function _energy_bins_kernel!(
        bins, @Const(xv), @Const(emin), @Const(inv_de), @Const(nbins),
        @Const(log_scale), @Const(m), @Const(c)
    )
    i = @index(Global)
    @inbounds v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
    E = _kinetic_energy(v, m, c)
    T = typeof(emin)
    E_T = T(E)
    b = if log_scale && E_T <= zero(T)
        Int32(0)
    else
        val = log_scale ? log10(E_T) : E_T
        idx = unsafe_trunc(Int32, floor((val - emin) * inv_de)) + Int32(1)
        (1 <= idx <= nbins) ? idx : Int32(0)
    end
    @inbounds bins[i] = b
end

@kernel function _vdf_hist_atomic_kernel!(
        counts, @Const(xv), @Const(v0), @Const(inv_dv), @Const(nbins), @Const(weights)
    )
    i = @index(Global)
    W = eltype(counts)
    @inbounds v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
    h = VDFHistogram(counts, v0, inv_dv, nbins)
    b = vdf_bin(h, v)
    if b > 0
        w = weights === nothing ? one(W) : @inbounds(W(weights[i]))
        @atomic counts[b] += w
    end
end

@kernel function _vdf_bins_kernel!(
        bins, @Const(xv), @Const(v0), @Const(inv_dv), @Const(nbins)
    )
    i = @index(Global)
    @inbounds v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
    T = eltype(v0)
    ix = unsafe_trunc(Int32, floor((T(v[1]) - v0[1]) * inv_dv[1])) + Int32(1)
    iy = unsafe_trunc(Int32, floor((T(v[2]) - v0[2]) * inv_dv[2])) + Int32(1)
    iz = unsafe_trunc(Int32, floor((T(v[3]) - v0[3]) * inv_dv[3])) + Int32(1)
    b = if 1 <= ix <= nbins[1] && 1 <= iy <= nbins[2] && 1 <= iz <= nbins[3]
        ix + nbins[1] * ((iy - Int32(1)) + nbins[2] * (iz - Int32(1)))
    else
        Int32(0)
    end
    @inbounds bins[i] = b
end

function _scatter_bins_host!(counts::AbstractArray{W}, bins_host, weights_host) where {W}
    c_host = Array(counts)
    @inbounds for i in eachindex(bins_host)
        b = bins_host[i]
        if b > 0
            c_host[b] += weights_host === nothing ? one(W) : W(weights_host[i])
        end
    end
    copyto!(counts, c_host)
    return counts
end

function TestParticle.accumulate_energy!(
        h::EnergyHistogram, xv::AbstractMatrix, m::Real,
        backend::Backend;
        c::Union{Nothing, Real} = nothing,
        weights::Union{Nothing, AbstractVector} = nothing,
        workgroup_size::Int = 256
    )
    n = size(xv, 1)
    weights !== nothing && length(weights) != n && throw(
        DimensionMismatch("weights length $(length(weights)) must match particle count $n.")
    )
    n == 0 && return h.counts

    if backend isa CPU
        W = eltype(h.counts)
        @inbounds for i in 1:n
            v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
            E = _kinetic_energy(v, m, c)
            b = energy_bin(h, E)
            if b > 0
                w = weights === nothing ? one(W) : W(weights[i])
                h.counts[b] += w
            end
        end
    elseif _supports_ka_atomic(backend)
        w_dev = (weights === nothing || get_backend(weights) == backend) ?
            weights : Adapt.adapt(backend, weights)
        c_T = c === nothing ? nothing : typeof(h.emin)(c)
        kernel! = _energy_hist_atomic_kernel!(backend, workgroup_size)
        kernel!(
            h.counts, xv, h.emin, h.inv_de, h.nbins, h.log_scale,
            typeof(h.emin)(m), c_T, w_dev; ndrange = n
        )
        _sync(backend)
    else
        bins_dev = KA.zeros(backend, Int32, n)
        c_T = c === nothing ? nothing : typeof(h.emin)(c)
        kernel! = _energy_bins_kernel!(backend, workgroup_size)
        kernel!(
            bins_dev, xv, h.emin, h.inv_de, h.nbins, h.log_scale,
            typeof(h.emin)(m), c_T; ndrange = n
        )
        _sync(backend)
        w_host = weights === nothing ? nothing : Array(weights)
        _scatter_bins_host!(h.counts, Array(bins_dev), w_host)
    end
    return h.counts
end

function TestParticle.accumulate_vdf!(
        h::VDFHistogram, xv::AbstractMatrix,
        backend::Backend;
        weights::Union{Nothing, AbstractVector} = nothing,
        workgroup_size::Int = 256
    )
    n = size(xv, 1)
    weights !== nothing && length(weights) != n && throw(
        DimensionMismatch("weights length $(length(weights)) must match particle count $n.")
    )
    n == 0 && return h.counts

    if backend isa CPU
        W = eltype(h.counts)
        @inbounds for i in 1:n
            v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
            b = vdf_bin(h, v)
            if b > 0
                w = weights === nothing ? one(W) : W(weights[i])
                h.counts[b] += w
            end
        end
    elseif _supports_ka_atomic(backend)
        w_dev = (weights === nothing || get_backend(weights) == backend) ?
            weights : Adapt.adapt(backend, weights)
        kernel! = _vdf_hist_atomic_kernel!(backend, workgroup_size)
        kernel!(h.counts, xv, h.v0, h.inv_dv, h.nbins, w_dev; ndrange = n)
        _sync(backend)
    else
        bins_dev = KA.zeros(backend, Int32, n)
        kernel! = _vdf_bins_kernel!(backend, workgroup_size)
        kernel!(bins_dev, xv, h.v0, h.inv_dv, h.nbins; ndrange = n)
        _sync(backend)
        w_host = weights === nothing ? nothing : Array(weights)
        _scatter_bins_host!(h.counts, Array(bins_dev), w_host)
    end
    return h.counts
end

end # module TestParticleKernelAbstractionsExt
