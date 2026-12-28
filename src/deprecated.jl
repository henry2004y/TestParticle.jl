# Kept for compatibility until the next breaking release, then removed.

@deprecate prepare_erased(; kw...) prepare(; erased = true, kw...)

export orbit, monitor

const _PLOTTING_STUB_MSG =
    "was removed in favor of SciML plotting recipes in Makie.jl / Plots.jl " *
    "(e.g. `lines(sol; idxs = (1, 2, 3))`) and the `TestParticleGUI` desktop app."

function orbit(args...; kwargs...)
    msg = "`orbit` is deprecated and will be removed in 0.29; it " * _PLOTTING_STUB_MSG
    Base.depwarn(msg, :orbit; force = true)
    throw(ErrorException(msg))
end

function monitor(args...; kwargs...)
    msg = "`monitor` is deprecated and will be removed in 0.29; it " * _PLOTTING_STUB_MSG
    Base.depwarn(msg, :monitor; force = true)
    throw(ErrorException(msg))
end
