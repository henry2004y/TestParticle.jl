# Optical-depth and gyroperiod adaptive collisional Boris stepping.

@noinline function _boris_missing()
    throw(
        ArgumentError(
            "OpticalDepthBoris() requires BorisPushers. Run `using BorisPushers` first, " *
                "or pass a Boris algorithm explicitly."
        )
    )
end

default_boris_alg(::Any) = _boris_missing()
default_boris_alg() = default_boris_alg(Val(:default))

"""
    OpticalDepthBoris(
        alg = default_boris_alg();
        safety = 0.05, max_optical_depth = 0.1, dt_min = 0.0, dt_max = Inf, max_substeps = 64
    )

Adaptive Boris/EM-BAOAB collisional stepper that bounds each step by both the local
gyroperiod fraction (`dt <= 2π * safety / |q_eff B / m|`) and the estimated local mean free
time (`dt <= max_optical_depth / ν_est`), clamped to `[dt_min, dt_max]`.

In `solve`, steps adaptively over `tspan`; in [`trace_boris_collisional!`](@ref), substeps
each macro interval `dt` using up to `max_substeps` adaptive substeps. Neutral states
(`q_state == 0`) have zero gyrofrequency and take longer ballistic steps governed solely by
collisional optical depth and `dt_max`.
"""
struct OpticalDepthBoris{A, T <: AbstractFloat}
    alg::A
    safety::T
    max_optical_depth::T
    dt_min::T
    dt_max::T
    max_substeps::Int32
    function OpticalDepthBoris{A, T}(
            alg::A, safety::T, max_optical_depth::T, dt_min::T, dt_max::T,
            max_substeps::Int32,
        ) where {A, T <: AbstractFloat}
        safety > 0 ||
            throw(ArgumentError("OpticalDepthBoris `safety` must be positive; got $safety."))
        max_optical_depth > 0 || throw(
            ArgumentError(
                "OpticalDepthBoris `max_optical_depth` must be positive; got $max_optical_depth."
            )
        )
        dt_min >= 0 ||
            throw(ArgumentError("OpticalDepthBoris `dt_min` must be non-negative; got $dt_min."))
        dt_max > dt_min || throw(
            ArgumentError(
                "OpticalDepthBoris requires `dt_max > dt_min`; got dt_min = $dt_min, dt_max = $dt_max."
            )
        )
        max_substeps >= 1 || throw(
            ArgumentError("OpticalDepthBoris `max_substeps` must be >= 1; got $max_substeps.")
        )
        return new{A, T}(alg, safety, max_optical_depth, dt_min, dt_max, max_substeps)
    end
end

function OpticalDepthBoris(
        alg = default_boris_alg();
        safety::Real = 0.05, max_optical_depth::Real = 0.1,
        dt_min::Real = 0.0, dt_max::Real = Inf, max_substeps::Integer = 64,
    )
    T = float(promote_type(typeof(safety), typeof(max_optical_depth), typeof(dt_min), typeof(dt_max)))
    return OpticalDepthBoris{typeof(alg), T}(
        alg, T(safety), T(max_optical_depth), T(dt_min), T(dt_max), Int32(max_substeps)
    )
end
