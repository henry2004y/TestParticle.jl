module test_direct_solve

using Test
using BorisPushers
using StaticArrays
using LinearAlgebra: norm

const _DIRECT_EVALS = Ref(0)
_counting_E(r, t) = (_DIRECT_EVALS[] += 1; SA[0.0, 0.0, 0.0])

@inline _zero_E(r, t) = SA[0.0, 0.0, 0.0]
@inline _const_Ey(r, t) = SA[0.0, 1.0, 0.0]
@inline _const_Bz(r, t) = SA[0.0, 0.0, 1.0]
@inline _grad_Bz(r, t) = SA[0.0, 0.0, 1.0 + 0.15 * r[1]]
@inline _null_Bz(r, t) = SA[0.0, 0.0, r[1]]
_dummy_f(u, p, t) = u

function _ref_solve(prob, alg; kwargs...)
    integ = SciMLBase.__init(prob, alg; kwargs...)
    SciMLBase.solve!(integ)
    return integ.sol
end

@testset "Direct __solve fast path" begin
    @testset "Fixed-step parity with OrdinaryDiffEqCore" begin
        let r0 = SA[0.1, -0.2, 0.3], v0 = SA[0.8, 0.2, -0.1],
                u0 = vcat(r0, v0), dt = 0.05, tspan = (0.0, 2.0)
            p_nr = (; q2m = 1.0, E = _const_Ey, B = _const_Bz)
            p_rel = (; q2m = 1.0, E = _const_Ey, B = _const_Bz, c = 2.0)

            prob_nr = ODEProblem(_dummy_f, u0, tspan, p_nr)
            for alg in (
                    Boris(),
                    MultistepBoris2(; n = 2),
                    MultistepBoris4(; n = 2),
                    MultistepBoris6(; n = 4),
                )
                sol = solve(prob_nr, alg; dt)
                ref = _ref_solve(prob_nr, alg; dt)
                @test sol.retcode == ReturnCode.Success
                @test sol.t ≈ ref.t atol = 1.0e-14
                @test sol.u ≈ ref.u rtol = 1.0e-13
                @test sol.stats.naccept == ref.stats.naccept
            end

            prob_rel = ODEProblem(_dummy_f, u0, tspan, p_rel)
            for alg in (Boris(), MultistepBoris6(; n = 4), Vay(), HigueraCary())
                sol = solve(prob_rel, alg; dt)
                ref = _ref_solve(prob_rel, alg; dt)
                @test sol.t ≈ ref.t atol = 1.0e-14
                @test sol.u ≈ ref.u rtol = 1.0e-13
            end
        end
    end

    @testset "Non-divisible tspan, backward integration, and containers" begin
        let u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
                p = (; q2m = 1.0, E = _zero_E, B = _const_Bz)
            prob_nd = ODEProblem(_dummy_f, u0, (0.0, 2π), p)
            for alg in (Boris(), MultistepBoris6(; n = 4))
                sol = solve(prob_nd, alg; dt = 0.1)
                ref = _ref_solve(prob_nd, alg; dt = 0.1)
                @test sol.t ≈ ref.t atol = 1.0e-13
                @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-12
            end

            # Backward integration and time-reversibility
            alg = MultistepBoris6(; n = 4)
            sol_fwd = solve(ODEProblem(_dummy_f, u0, (0.0, 1.0), p), alg; dt = 0.05)
            prob_bwd = ODEProblem(_dummy_f, sol_fwd.u[end], (1.0, 0.0), p)
            sol_bwd = solve(prob_bwd, alg; dt = -0.05)
            ref_bwd = _ref_solve(prob_bwd, alg; dt = -0.05)
            @test sol_bwd.t ≈ ref_bwd.t atol = 1.0e-14
            @test sol_bwd.u[end] ≈ u0 atol = 1.0e-13

            # Float32 and mutable Vector preservation
            u0_32 = Float32[0, 0, 0, 1, 0, 0]
            p_32 = (; q2m = 1.0f0, E = _const_Ey, B = _const_Bz)
            prob_32 = ODEProblem(_dummy_f, u0_32, (0.0f0, 1.0f0), p_32)
            sol_32 = solve(prob_32, alg; dt = 0.1f0)
            @test eltype(sol_32.t) === Float32
            @test eltype(sol_32.u[1]) === Float32
            @test sol_32.u[1] isa Vector{Float32}
        end
    end

    @testset "saveat, save flags, single evaluation, and isoutside" begin
        let u0 = SA[0.0, 0.0, 0.0, 1.0e5, 0.0, 0.0],
                dt = 1.0e-3, nsteps = 100, tspan = (0.0, nsteps * dt)
            p_cnt = (; q2m = 1.0, E = _counting_E, B = _const_Bz)
            prob_cnt = ODEProblem(_dummy_f, u0, tspan, p_cnt)
            for (kw, exp_evals) in (
                    ((;), nsteps + 1),
                    ((; save_everystep = false), nsteps + 1),
                    ((; save_start = false, save_end = false), nsteps),
                    ((; saveat = 0.01), nsteps + 1),
                    ((; saveat = 0.015:0.015:0.09), nsteps),
                    ((; saveat = 0.0:0.02:0.08), nsteps),
                    (
                        (; save_everystep = false, save_start = false, save_on = false),
                        nsteps + 1,
                    ),
                )
                _DIRECT_EVALS[] = 0
                sol = solve(prob_cnt, MultistepBoris6(; n = 4); dt, kw...)
                @test _DIRECT_EVALS[] == exp_evals
                ref = _ref_solve(prob_cnt, MultistepBoris6(; n = 4); dt, kw...)
                @test sol.t ≈ ref.t atol = 1.0e-13
                @test sol.u ≈ ref.u rtol = 1.0e-12
            end

            sol_sa_only = solve(prob_cnt, MultistepBoris6(; n = 4); dt, saveat = 0.01)
            sol_sa_both = solve(
                prob_cnt, MultistepBoris6(; n = 4);
                dt, saveat = 0.01, save_everystep = true
            )
            @test sol_sa_both.t ≈ sol_sa_only.t atol = 1.0e-13
            @test sol_sa_both.u ≈ sol_sa_only.u rtol = 1.0e-12

            _DIRECT_EVALS[] = 0
            sol_iso_false = SciMLBase.__solve(
                prob_cnt, MultistepBoris6(; n = 4);
                dt, saveat = 0.01, isoutside = (u, p, t) -> false
            )
            @test _DIRECT_EVALS[] == nsteps + 1
            sol_no_iso = solve(prob_cnt, MultistepBoris6(; n = 4); dt, saveat = 0.01)
            @test sol_iso_false.t ≈ sol_no_iso.t atol = 1.0e-13
            @test sol_iso_false.u ≈ sol_no_iso.u rtol = 1.0e-12

            # Early termination + rollback under both save_everystep and saveat
            p_ball = (; q2m = 1.0, E = _zero_E, B = _zero_E)
            prob_ball = ODEProblem(
                _dummy_f, SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 10.0), p_ball
            )
            outside_x(u, p, t) = u[1] > 0.5
            sol_out = SciMLBase.__solve(
                prob_ball, Boris(); dt = 0.125, isoutside = outside_x
            )
            @test sol_out.retcode == ReturnCode.Terminated
            @test sol_out.t[end] ≈ 0.5
            @test sol_out.u[end][1] ≈ 0.5
            @test all(u -> u[1] <= 0.5, sol_out.u)

            sol_out_sv = SciMLBase.__solve(
                prob_ball, Boris();
                dt = 0.125, saveat = 0.2, isoutside = outside_x
            )
            @test sol_out_sv.retcode == ReturnCode.Terminated
            @test all(u -> u[1] <= 0.5, sol_out_sv.u)
        end
    end

    @testset "Adaptive pushers, magnetic-null dtmax, and type stability" begin
        let u0 = SA[0.0, 0.0, 0.0, 0.8, 0.0, 0.0], tspan = (0.0, 4π)
            p_grad = (; q2m = 1.0, E = _zero_E, B = _grad_Bz, c = 1.0)
            prob_grad = ODEProblem(_dummy_f, u0, tspan, p_grad)

            for alg in (
                    AdaptiveBoris(; safety = 0.05),
                    AdaptiveMultistepBoris{6}(; n = 4, safety = 0.1),
                    AdaptiveVay(; safety = 0.05),
                    AdaptiveHigueraCary(; safety = 0.05),
                )
                sol = solve(prob_grad, alg; dt = 0.2)
                ref = _ref_solve(prob_grad, alg; dt = 0.2)
                @test sol.retcode == ReturnCode.Success
                @test sol.t ≈ ref.t rtol = 1.0e-12
                @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-11
                @test norm(sol.u[end][4:6]) ≈ norm(u0[4:6]) rtol = 1.0e-11
            end

            # Backward adaptive stepping with saveat
            alg6 = AdaptiveMultistepBoris{6}(; n = 4, safety = 0.1)
            prob_bwd = ODEProblem(_dummy_f, u0, (4π, 0.0), p_grad)
            sol_bwd = solve(prob_bwd, alg6; saveat = 1.0)
            @test sol_bwd.retcode == ReturnCode.Success
            @test issorted(sol_bwd.t; rev = true)
            @test sol_bwd.t[1] == 4π && sol_bwd.t[end] == 0.0

            # Crossing magnetic null starting at B = 0 with dtmax
            p_null = (; q2m = 1.0, E = _zero_E, B = _null_Bz)
            prob_null = ODEProblem(
                _dummy_f, SA[0.0, 0.0, 0.0, 0.5, 0.0, 0.0], (0.0, 2.0), p_null
            )
            sol_null = solve(prob_null, alg6; dtmax = 0.1)
            @test sol_null.retcode == ReturnCode.Success
            @test sol_null.t[end] == 2.0
            @test maximum(diff(sol_null.t)) <= 0.1 + 1.0e-12
            @test_throws ArgumentError solve(prob_null, alg6)

            # @inferred direct __solve
            prob_inf = ODEProblem(
                _dummy_f, SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0),
                (; q2m = 1.0, E = _const_Ey, B = _grad_Bz),
            )
            @inferred SciMLBase.__solve(
                prob_inf, MultistepBoris6(; n = 4);
                dt = 0.05, saveat = 0.2, isoutside = (u, p, t) -> u[1] > 10.0
            )
            @inferred SciMLBase.__solve(
                prob_inf, alg6;
                dtmax = 0.1, saveat = 0.2, isoutside = (u, p, t) -> u[1] > 10.0
            )
        end
    end
end

end # module test_direct_solve
