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
            @test length(sol_sa_both.t) == nsteps + 1
            @test allunique(sol_sa_both.t)
            @test all(
                k -> isapprox(
                    sol_sa_both(sol_sa_only.t[k]), sol_sa_only.u[k]; rtol = 1.0e-12
                ),
                eachindex(sol_sa_only.t),
            )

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

    @testset "Review edge cases (saveat+everystep, mixed Float32, bounds, big t)" begin
        let u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
                p = (; q2m = 1.0, E = _zero_E, B = _const_Bz),
                prob = ODEProblem(_dummy_f, u0, (0.0, 1.0), p),
                sa = [0.1, 0.25, 0.6]
            sol_fx = solve(prob, Boris(); dt = 0.25, saveat = sa, save_everystep = true)
            ref_fx = _ref_solve(
                prob, Boris(); dt = 0.25, saveat = sa, save_everystep = true
            )
            @test sol_fx.t ≈ ref_fx.t atol = 1.0e-14
            @test sol_fx.u ≈ ref_fx.u rtol = 1.0e-13
            @test allunique(sol_fx.t)

            alg_ad = AdaptiveBoris(; safety = 0.05)
            sol_ad = solve(prob, alg_ad; dt = 0.25, saveat = sa, save_everystep = true)
            ref_ad = _ref_solve(
                prob, alg_ad; dt = 0.25, saveat = sa, save_everystep = true
            )
            @test sol_ad.t ≈ ref_ad.t atol = 1.0e-14
            @test sol_ad.u ≈ ref_ad.u rtol = 1.0e-12
            @test allunique(sol_ad.t)

            # Mixed-precision Float32 times/state with Float64 q2m + saveat
            u0_32 = SA[0.0f0, 0.0f0, 0.0f0, 1.0f0, 0.0f0, 0.0f0]
            p_mix = (; q2m = 1.0, E = _zero_E, B = _grad_Bz)
            prob_mix = ODEProblem(_dummy_f, u0_32, (0.0f0, 1.0f0), p_mix)
            sol_mix = solve(prob_mix, AdaptiveBoris(; safety = 0.1); saveat = 0.25f0)
            @test eltype(sol_mix.t) === Float32
            @test sol_mix.retcode == ReturnCode.Success
            @test sol_mix.t ≈ [0.0f0, 0.25f0, 0.5f0, 0.75f0, 1.0f0]

            # Explicit initial dt clamped to [dtmin, dtmax]
            sol_max = solve(prob, AdaptiveBoris(); dt = 0.5, dtmax = 0.1)
            @test diff(sol_max.t)[1] ≈ 0.1
            sol_min = solve(prob, AdaptiveBoris(); dt = 0.01, dtmin = 0.05)
            @test diff(sol_min.t)[1] ≈ 0.05

            # Unrepresentable adaptive increment stops cleanly at t_cur
            prob_big = ODEProblem(_dummy_f, u0, (1.0e16, 1.0e16 + 100.0), p)
            sol_big = solve(prob_big, AdaptiveBoris(; safety = 0.1); maxiters = 100)
            @test sol_big.retcode == ReturnCode.DtLessThanMin
            @test sol_big.stats.naccept == 0
            @test sol_big.t == [1.0e16]
            @test sol_big.u == [u0]

            sol_big_end = solve(
                prob_big, AdaptiveBoris(; safety = 0.1);
                maxiters = 100, save_start = false, save_end = true,
            )
            @test sol_big_end.retcode == ReturnCode.DtLessThanMin
            @test sol_big_end.t == [1.0e16]
            @test sol_big_end.u == [u0]
        end
    end
end

end # module test_direct_solve
