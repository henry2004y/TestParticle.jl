module test_callbacks

using Test
using BorisPushers
using StaticArrays
using LinearAlgebra: norm

const dummy_f(u, p, t) = u
const dummy_f!(du, u, p, t) = nothing

@testset "Callbacks and reeval_internals_due_to_modification!" begin
    @testset "DiscreteCallback modifying velocity (out-of-place and in-place)" begin
        let E0(r, t) = SA[0.0, 0.2, 0.0],
                B0(r, t) = SA[0.0, 0.0, 1.0 + 0.1 * r[1]],
                param = (; q2m = 1.0, E = E0, B = B0, c = 2.0),
                dt = 0.05,
                t_kick = 0.5,
                t_end = 1.5

            for alg in (
                    Boris(), MultistepBoris2(n = 2), Vay(), HigueraCary(),
                    AdaptiveBoris(safety = 0.1),
                )
                # Out-of-place SVector path
                u0_s = SA[0.0, 0.0, 0.0, 1.0, 0.2, 0.1]
                kicked_s = Ref(false)
                state_at_kick_s = Ref(u0_s)
                t_at_kick_s = Ref(0.0)
                cb_s = DiscreteCallback(
                    (u, t, integrator) -> !kicked_s[] && t >= t_kick,
                    function (integrator)
                        kicked_s[] = true
                        u = integrator.u
                        integrator.u = SA[u[1], u[2], u[3], -u[4], 0.5 * u[5], u[6] + 0.3]
                        state_at_kick_s[] = integrator.u
                        t_at_kick_s[] = integrator.t
                        return
                    end
                )
                prob_s = ODEProblem(dummy_f, u0_s, (0.0, t_end), param)
                sol_s = solve(prob_s, alg; dt, callback = cb_s)
                @test kicked_s[]

                # Reference solve starting directly from the post-callback state
                prob_ref = ODEProblem(
                    dummy_f, state_at_kick_s[], (t_at_kick_s[], t_end), param
                )
                # Fixed-step algorithms match to machine precision when dt is unchanged;
                # adaptive stepping agrees to second order even if dt differs slightly.
                if !(alg isa AdaptiveBoris)
                    sol_ref = solve(prob_ref, alg; dt)
                    @test sol_s.u[end] ≈ sol_ref.u[end] rtol = 1.0e-12
                else
                    sol_ref = solve(prob_ref, alg; dt = dt / 4)
                    @test sol_s.u[end] ≈ sol_ref.u[end] rtol = 1.0e-2
                end

                # In-place mutable Vector path (BorisCache)
                u0_m = [0.0, 0.0, 0.0, 1.0, 0.2, 0.1]
                kicked_m = Ref(false)
                cb_m = DiscreteCallback(
                    (u, t, integrator) -> !kicked_m[] && t >= t_kick,
                    function (integrator)
                        kicked_m[] = true
                        integrator.u[4] = -integrator.u[4]
                        integrator.u[5] *= 0.5
                        integrator.u[6] += 0.3
                        return
                    end
                )
                prob_m = ODEProblem(
                    ODEFunction{true}(dummy_f!), u0_m, (0.0, t_end), param
                )
                sol_m = solve(prob_m, alg; dt, callback = cb_m)
                @test kicked_m[]
                @test sol_m.u[end] ≈ sol_s.u[end] rtol = 1.0e-13
            end
        end
    end

    @testset "DiscreteCallback moving position refreshes cached fields" begin
        let E_grad(r, t) = SA[0.1 * r[1], 0.0, 0.0],
                B_grad(r, t) = SA[0.0, 0.0, 1.0 + 0.5 * r[1]],
                param = (; q2m = 1.0, E = E_grad, B = B_grad),
                dt = 0.05,
                u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
                moved = Ref(false),
                post_state = Ref(u0),
                post_t = Ref(0.0)

            cb = DiscreteCallback(
                (u, t, integrator) -> !moved[] && t >= 0.5,
                function (integrator)
                    moved[] = true
                    u = integrator.u
                    integrator.u = SA[u[1] + 2.0, u[2], u[3], u[4], u[5], u[6]]
                    post_state[] = integrator.u
                    post_t[] = integrator.t
                    return
                end
            )
            prob = ODEProblem(dummy_f, u0, (0.0, 1.5), param)
            sol = solve(prob, Boris(); dt, callback = cb)
            @test moved[]

            sol_ref = solve(
                ODEProblem(dummy_f, post_state[], (post_t[], 1.5), param),
                Boris(); dt
            )
            @test sol.u[end] ≈ sol_ref.u[end] rtol = 1.0e-12
        end
    end

    @testset "ContinuousCallback elastic reflection" begin
        let E_zero(r, t) = SA[0.0, 0.0, 0.0],
                B_zero(r, t) = SA[0.0, 0.0, 0.0],
                param = (; q2m = 1.0, E = E_zero, B = B_zero),
                u0 = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0]

            condition(u, t, integrator) = u[1] - 0.5
            affect!(integrator) = (integrator.u[4] = -integrator.u[4])
            cb = ContinuousCallback(condition, affect!)
            prob = ODEProblem(ODEFunction{true}(dummy_f!), u0, (0.0, 1.0), param)
            sol = solve(prob, Boris(); dt = 0.05, callback = cb)
            # Ballistic motion reflects at x = 0.5 (t = 0.5), returns to x = 0 at t = 1.0.
            @test sol.u[end][1] ≈ 0.0 atol = 1.0e-6
            @test sol.u[end][4] ≈ -1.0 atol = 1.0e-12

            # Adaptive Boris controllers with ContinuousCallback on SVector in non-zero E/B
            E_cb(r, t) = SA[0.0, 0.1, 0.0]
            B_cb(r, t) = SA[0.0, 0.0, 1.0]
            param_cb = (; q2m = 1.0, E = E_cb, B = B_cb, c = 2.0)
            u0_cb = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
            cb_oop = ContinuousCallback(
                (u, t, integrator) -> u[1] - 0.3,
                function (integrator)
                    u = integrator.u
                    integrator.u = SA[u[1], u[2], u[3], -u[4], u[5], u[6]]
                    return
                end
            )
            prob_oop = ODEProblem(dummy_f, u0_cb, (0.0, 1.0), param_cb)
            for alg in (
                    AdaptiveBoris(; safety = 0.1),
                    AdaptiveVay(; safety = 0.1),
                    AdaptiveHigueraCary(; safety = 0.1),
                )
                sol_adap = solve(prob_oop, alg; dt = 0.05, callback = cb_oop)
                @test sol_adap.retcode == ReturnCode.Success
                @test sol_adap.u[end][1] < 0.3
            end
        end
    end
end

end # module test_callbacks
