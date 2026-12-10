module BorisPushersCheckpointingExt

using BorisPushers
using BorisPushers: AbstractBoris, advance_boris, update_velocity_half,
    update_velocity_node
using Checkpointing
using Checkpointing: Revolve, Scheme, @ad_checkpoint
using Enzyme
using MuladdMacro: @muladd
using StaticArrays: SVector

mutable struct _BorisCheckpointState{TR, TV, TP, TDT, TT0, TA <: AbstractBoris}
    r::TR
    v_half::TV
    p::TP
    dt::TDT
    t0::TT0
    alg::TA
end

@muladd function BorisPushers.trace_boris_checkpointed(
        r0, v0, p, dt, t0, nt::Integer, alg::AbstractBoris = Boris();
        scheme::Scheme = Revolve(
            min(max(1, Int(nt)), max(1, round(Int, sqrt(max(1, Int(nt))))))
        )
    )
    nt >= 0 || throw(ArgumentError("nt must be non-negative; got $nt."))
    r_init = SVector{3}(r0[1], r0[2], r0[3])
    v_init = SVector{3}(v0[1], v0[2], v0[3])
    nt == 0 && return (r_init, v_init)

    v_half0 = update_velocity_half(v_init, r_init, dt, t0, p, alg)
    T_r = promote_type(eltype(r_init), eltype(v_half0), typeof(dt))
    r0_T = SVector{3, T_r}(r_init)
    dt_T, t0_T = promote(dt, t0)
    state = _BorisCheckpointState(r0_T, v_half0, p, dt_T, t0_T, alg)

    nsteps = Int(nt)
    @ad_checkpoint scheme for it in 1:nsteps
        t = state.t0 + (it - 1) * state.dt
        r_new, v_half_new = advance_boris(
            state.v_half, state.r, state.dt, t, state.p, state.alg
        )
        state.r = r_new
        state.v_half = v_half_new
        nothing
    end

    t_end = state.t0 + nsteps * state.dt
    v_end = update_velocity_node(
        state.v_half, state.r, state.dt, t_end, state.p, state.alg
    )
    return (state.r, v_end)
end

end # module BorisPushersCheckpointingExt
