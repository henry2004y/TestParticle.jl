module test_boris

# Load the shared fixtures into Main so that `using ..test_common` resolves even
# when this file is run on its own.
if !isdefined(Main, :test_common)
    Base.include(Main, joinpath(@__DIR__, "test_common.jl"))
end

using Test
using TestParticle
using TestParticle: ZeroField
import TestParticle.ForwardDiff
import TestParticle as TP
using BorisPushers
using KernelAbstractions: CPU
using StaticArrays
using OrdinaryDiffEq
using LinearAlgebra
using Distributed
import TestParticle.Adapt
using ..test_common:
    uniform_B_strong, zero_field, unit_Ey, unit_Bz, constant_E, gradient_B,
    time_varying_B, prob_func_vy_by_id

"B field that only exists for t > 5, to pin down that absolute time is used."
B_after_five(r, t) = t > 5 ? SA[0.0, 0.0, 0.01] : SA[0.0, 0.0, 0.0]

"Uniform B that grows linearly in time, so the betatron term is nonzero."
B_growing(x, t) = SA[0.0, 0.0, 0.01 * (1.0 + 1.0e7 * t)]

struct _CustomHostMatrix{T, M <: AbstractMatrix{T}} <: AbstractMatrix{T}
    data::M
    allow_scalar::Bool
end
Base.size(m::_CustomHostMatrix) = size(m.data)
function Base.getindex(m::_CustomHostMatrix, i::Int, j::Int)
    m.allow_scalar || error("scalar indexing forbidden")
    return m.data[i, j]
end
function Base.setindex!(m::_CustomHostMatrix, v, i::Int, j::Int)
    m.allow_scalar || error("scalar indexing forbidden")
    return (m.data[i, j] = v)
end

"Per-trajectory initial state; `ctx.sim_id` keeps the draws thread-safe."
function prob_func_boris_immutable(prob, ctx)
    return remake(prob; u0 = [prob.u0[1:4]..., ctx.sim_id * 1.0e5, prob.u0[6]])
end

"Total energy of a full-orbit state in the constant E and gradient B field."
function total_energy(u)
    K = 0.5 * Electron.m * norm(u[4:6])^2 # Kinetic Energy
    U = Electron.q * (-1.0e5 * u[2])      # Potential Energy
    return K + U
end

@testset "Boris Solvers" begin
    @testset "Basic Boris" begin
        x0 = [0.0, 0.0, 0.0]
        v0 = [0.0, 1.0e5, 0.0]
        stateinit = [x0..., v0...]
        tspan = (0.0, 3.0e-8)
        dt = 3.0e-11
        param = prepare(; B = uniform_B_strong, species = Electron)
        prob = TraceProblem(stateinit, tspan, param)

        sol = solve(prob, Boris(); dt, saveat = 10 * dt)

        @test sol.u[end] ≈ [
            -0.00010199137926394769, 3.46340469171306e-5, 0.0,
            -60893.043824907196, -79322.36263335795, 0.0,
        ]
        @test length(sol.t) == length(sol.u)

        t = tspan[2] / 2
        @test sol(t) ≈ [
            -3.8587882024745045e-5, 5.3855907133664956e-5, 0.0,
            -94689.58829601014, 32154.033469101283, 0.0,
        ]

        ensemble_prob = TraceProblem(
            stateinit, tspan, param; prob_func = prob_func_boris_immutable
        )
        saveat = 1000 * dt

        sols = solve(
            ensemble_prob, Boris(), EnsembleThreads();
            dt, saveat, trajectories = 4
        )
        @test sum(s -> sum(s.u[end][4]), sols.u) ≈ -608930.4382490724

        sols = solve(
            ensemble_prob, Boris(), EnsembleSerial();
            dt, saveat, trajectories = 2
        )
        @test sum(s -> sum(s.u[end]), sols.u) ≈ -420646.2195768674

        x0 = [-1.0, 0.0, 0.0]
        v0 = [1.0e6, 0.0, 0.0]
        stateinit = [x0..., v0...]
        tspan = (0.0, 0.01)
        dt = 1.0e-4
        param = prepare(; B = time_varying_B, species = Electron)
        prob = TraceProblem(stateinit, tspan, param)
        sol = solve(prob, Boris(); dt, saveat = 100 * dt)
        @test sol[1, end] ≈ -512.8807214528281

        new_tspan = (0.0, 2.0e-8)
        new_prob = remake(prob; tspan = new_tspan)
        @test new_prob.tspan == new_tspan
    end

    @testset "Multistep Boris" begin
        # E cross B drift
        # E = (0, 1, 0), B = (0, 0, 1)
        # Analytic solution: particle moves at constant velocity v_drift = (1, 0, 0)
        # Position at t=10 should be (10, 0, 0)
        # q = 1, m = 1
        param = (; q2m = 1.0, m = 1.0, E = unit_Ey, B = unit_Bz, F = ZeroField())

        # Initial condition: start at origin with the drift velocity
        u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        tspan = (0.0, 10.0)
        dt = 0.1

        prob = TP.TraceProblem(u0, tspan, param)

        # Solve with standard Boris (n=1 by default)
        sol_std = solve(prob, Boris(); dt)

        # 2-step
        sol_multi_2 = solve(
            prob, MultistepBoris{2}(; n = 2); dt
        )

        @test sol_std.u[end][1] ≈ 10.0 atol = 1.0e-6
        @test sol_multi_2.u[end][1] ≈ 10.0 atol = 1.0e-6

        # Check velocities
        @test sol_std.u[end][4] ≈ 1.0 atol = 1.0e-6
        @test sol_multi_2.u[end][4] ≈ 1.0 atol = 1.0e-6

        # Test Gyrating particle
        # B = (0, 0, 1), E = 0, v = (1, 0, 0)
        # Gyroradius r = mv/qB = 1, gyroperiod T = 2πm/qB = 2π
        param_gyro = (; q2m = 1.0, m = 1.0, E = ZeroField(), B = unit_Bz, F = ZeroField())
        u0_gyro = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]

        prob_gyro = TP.TraceProblem(u0_gyro, (0.0, 2π), param_gyro)

        sol_1step_gyro = solve(
            prob_gyro, Boris(); dt = 0.1
        )
        sol_2step_gyro = solve(
            prob_gyro, MultistepBoris{2}(; n = 2); dt = 0.1
        )
        sol_4step_gyro = solve(
            prob_gyro, MultistepBoris{2}(; n = 4); dt = 0.1
        )

        # After one period, should return to origin
        @test hypot(@views sol_1step_gyro.u[end][1:3]...) < 0.02
        @test hypot(@views sol_2step_gyro.u[end][1:3]...) < 0.02
        @test hypot(@views sol_4step_gyro.u[end][1:3]...) < 0.02

        # Energy conservation check (E=0 implies |v| is constant)
        v0_norm = hypot(@views u0_gyro[4:6]...)

        for sol in (sol_1step_gyro, sol_2step_gyro, sol_4step_gyro)
            v_end = @view sol.u[end][4:6]
            @test hypot(v_end...) ≈ v0_norm atol = 2.0e-3
        end
    end

    @testset "Hyper Boris" begin
        # E cross B drift tests
        param = (; q2m = 1.0, m = 1.0, E = unit_Ey, B = unit_Bz, F = ZeroField())
        u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        tspan = (0.0, 10.0)
        dt = 0.1

        prob = TP.TraceProblem(u0, tspan, param)

        # 2-step Hyper Boris (N=4, N=6)
        sol_hyper_4 = solve(
            prob, MultistepBoris{4}(; n = 2); dt
        )
        sol_hyper_6 = solve(
            prob, MultistepBoris{6}(; n = 2); dt
        )
        sol_hyper_single = solve(
            prob, MultistepBoris{4}(; n = 1); dt
        )

        @test sol_hyper_4.u[end][1] ≈ 10.0 atol = 1.0e-6
        @test sol_hyper_6.u[end][1] ≈ 10.0 atol = 1.0e-6
        @test sol_hyper_single.u[end][1] ≈ 10.0 atol = 1.0e-6

        @test sol_hyper_4.u[end][4] ≈ 1.0 atol = 1.0e-6
        @test sol_hyper_6.u[end][4] ≈ 1.0 atol = 1.0e-6
        @test sol_hyper_single.u[end][4] ≈ 1.0 atol = 1.0e-6

        # Gyrating particle test
        param_gyro = (; q2m = 1.0, m = 1.0, E = ZeroField(), B = unit_Bz, F = ZeroField())
        u0_gyro = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        prob_gyro = TP.TraceProblem(u0_gyro, (0.0, 2π), param_gyro)

        sol_hyper_4_gyro = solve(
            prob_gyro, MultistepBoris{4}(; n = 4); dt = 0.1
        )
        sol_hyper_6_gyro = solve(
            prob_gyro, MultistepBoris{6}(; n = 4); dt = 0.1
        )

        @test hypot(@views sol_hyper_4_gyro.u[end][1:3]...) < 0.02
        @test hypot(@views sol_hyper_6_gyro.u[end][1:3]...) < 0.02

        v0_norm = hypot(@views u0_gyro[4:6]...)
        for sol in (sol_hyper_4_gyro, sol_hyper_6_gyro)
            v_end = @view sol.u[end][4:6]
            @test hypot(v_end...) ≈ v0_norm atol = 2.0e-3
        end
    end

    @testset "Adaptive Boris" begin
        # Check constructor default
        alg1 = AdaptiveBoris(safety = 0.1)
        @test alg1.safety == 0.1

        x0 = [0.0, 0.0, 0.0]
        v0 = [1.0e7, 0.0, 0.0]
        stateinit = [x0..., v0...]

        tperiod = TP.get_gyroperiod(0.01; species = Electron)
        tspan = (0.0, 200 * tperiod)

        alg_adaptive = AdaptiveBoris(safety = 0.1)

        param = prepare(; E = constant_E, B = gradient_B, species = Electron)
        prob = TraceProblem(stateinit, tspan, param)

        sol = solve(prob, alg_adaptive)

        dt_end = sol.t[end - 1] - sol.t[end - 2]
        dt_start = sol.t[11] - sol.t[10]

        @test dt_end < 0.8 * dt_start

        @test isapprox(total_energy(sol.u[end]), total_energy(sol.u[1]), rtol = 1.0e-3)
    end

    @testset "Nonzero tspan[1]" begin
        # Start at t=10. If absolute time is used, B should be 0.01.
        param = prepare(; B = B_after_five)

        tspan = (10.0, 10.1)
        dt = 0.001
        u0 = [0.0, 0.0, 0.0, 1.0e5, 0.0, 0.0]
        prob = TraceProblem(u0, tspan, param)

        # Standard Boris
        sol_boris = solve(prob, Boris(); dt = dt)
        # If B was 0.01, vx should have changed significantly
        @test abs(sol_boris.u[end][4]) < 1.0e5 - 100

        # Adaptive Boris
        alg_adaptive = AdaptiveBoris(safety = 0.1)
        sol_adaptive = solve(prob, alg_adaptive)
        @test abs(sol_adaptive.u[end][4]) < 1.0e5 - 100
    end

    @testset "Output saving flags" begin
        x0 = [0.0, 0.0, 0.0]
        v0 = [0.0, 1.0e5, 0.0]
        stateinit = [x0..., v0...]
        tspan = (0.0, 3.0e-8)
        dt = 3.0e-11
        param = prepare(; B = uniform_B_strong, species = Electron)
        prob = TraceProblem(stateinit, tspan, param)

        # Baseline: save_everystep=true (default), save_start=true, save_end=true
        # nt = 1000, so nout = 1001 (0, 1, ..., 1000)
        sol = solve(prob, Boris(); dt = dt)
        @test length(sol.u) == 1001
        @test sol.t[1] == tspan[1]
        @test sol.t[end] == tspan[2]

        # Scenario 2: Only final state
        sol = solve(
            prob, Boris(); dt = dt,
            save_everystep = false, save_start = false,
            save_end = true
        )
        @test length(sol.u) == 1
        @test sol.t[1] == tspan[2]

        # Scenario 3: Start and End
        sol = solve(
            prob, Boris(); dt = dt,
            save_everystep = false, save_start = true,
            save_end = true
        )
        @test length(sol.u) == 2
        @test sol.t[1] == tspan[1]
        @test sol.t[end] == tspan[2]

        # Scenario 4: Only start
        sol = solve(
            prob, Boris(); dt = dt,
            save_everystep = false, save_start = true,
            save_end = false
        )
        @test length(sol.u) == 1
        @test sol.t[1] == tspan[1]

        # Scenario 5: Every step but no start/end
        sol = solve(
            prob, Boris(); dt = dt,
            save_everystep = true,
            save_start = false, save_end = false
        )
        # Steps: 1, 2, ..., 999.
        @test length(sol.u) == 999
        @test sol.t[1] ≈ tspan[1] + dt
        @test sol.t[end] ≈ tspan[1] + 999 * dt

        # Scenario 6: Requested times. Only the interior is taken from `saveat`,
        # since the two ends are reported separately.
        sol = solve(
            prob, Boris(); dt = dt, saveat = 3 * dt,
            save_everystep = true, save_start = true,
            save_end = true
        )
        @test length(sol.u) == 335
        @test sol.t[1] == tspan[1]
        @test sol.t[2] ≈ tspan[1] + 3 * dt
        @test sol.t[end - 1] ≈ tspan[1] + 999 * dt
        @test sol.t[end] == tspan[2]

        # Multistep Boris test
        sol_ms = solve(
            prob, MultistepBoris{2}(; n = 2);
            dt = dt,
            save_everystep = false, save_start = true,
            save_end = true
        )
        @test length(sol_ms.u) == 2
        @test sol_ms.t[1] == tspan[1]
        @test sol_ms.t[end] == tspan[2]

        # E=0, B=[0,0,0.01].
        E_saved, B_saved = get_fields(solve(prob, Boris(); dt, saveat = 10 * dt))
        @test E_saved[1] == [0.0, 0.0, 0.0]
        @test B_saved[1] == [0.0, 0.0, 0.01]
    end

    @testset "Save work" begin
        # Case 1: Gradient Drift Work
        # E = [0, 1e5, 0]
        # B = [0, 0, 0.01 * (1 + x)] => b=[0,0,1], ∇B=[0.01, 0, 0]
        # b x ∇B = [0, 0.01, 0]
        # P_grad ~ (b x ∇B) . E = 1000
        # P_par = 0 (E.b = 0)
        # P_fermi = 0 (b constant direction => κ=0)
        # P_betatron = 0 (static B)

        x0 = [0.0, 0.0, 0.0]
        v0 = [1.0e5, 0.0, 0.0] # v perp to B
        stateinit = [x0..., v0...]
        tspan = (0.0, 1.0e-9)
        dt = 1.0e-11

        param = prepare(; E = constant_E, B = gradient_B, species = Electron)
        prob = TraceProblem(stateinit, tspan, param)

        work = get_work_rates(solve(prob, Boris(); dt))[1]
        @test work[1] ≈ 0.0 atol = 1.0e-10 # P_par
        @test work[2] ≈ 0.0 atol = 1.0e-10 # P_fermi
        @test abs(work[3]) > 0.0       # P_grad should be non-zero
        @test work[4] ≈ 0.0 atol = 1.0e-10 # P_betatron

        # Case 2: Betatron Acceleration
        # B = [0, 0, 0.01 * (1 + 1e7 * t)]
        # E = 0
        # dB/dt = 0.01 * 1e7 = 1e5
        # P_betatron = mu * dB/dt
        param_beta = prepare(; B = B_growing, species = Electron)
        prob_beta = TraceProblem(stateinit, tspan, param_beta)

        work_beta = get_work_rates(solve(prob_beta, Boris(); dt))[1]
        @test work_beta[4] > 0.0 # P_betatron should be positive

        # Multistep Boris
        work_ms = get_work_rates(solve(prob, MultistepBoris{2}(; n = 2); dt))[1]
        @test work_ms[1] ≈ 0.0 atol = 1.0e-10
        @test abs(work_ms[3]) > 0.0

        # Adaptive Boris
        alg_adaptive = AdaptiveBoris(safety = 0.1)
        work_adaptive = get_work_rates(solve(prob, alg_adaptive))[1]
        @test work_adaptive[1] ≈ 0.0 atol = 1.0e-10
        @test abs(work_adaptive[3]) > 0.0
    end

    @testset "Post-processing fields and work" begin
        x0 = [0.0, 0.0, 0.0]
        v0 = [1.0e5, 0.0, 0.0]
        stateinit = [x0..., v0...]
        tspan = (0.0, 1.0e-9)
        dt = 1.0e-11

        param = prepare(; E = constant_E, B = gradient_B, species = Electron)
        prob = TraceProblem(stateinit, tspan, param)

        sol = solve(prob, Boris(); dt)

        E_post, B_post = get_fields(sol)
        work_post = get_work_rates(sol)

        u_end, t_end = sol.u[end], sol.t[end]
        r_end = u_end[1:3]
        @test E_post[end] ≈ param.E(r_end, t_end)
        @test B_post[end] ≈ param.B(r_end, t_end)
        @test work_post[end] ≈ get_work_rates(u_end, param, t_end)

        sol32 = solve(TraceProblem(Float32.(stateinit), tspan, param), Boris(); dt)
        E32, B32 = get_fields(sol32)
        @test eltype(E32[1]) === eltype(B32[1]) === Float32
        @test eltype(get_work_rates(sol32)[1]) === Float32
    end

    @testset "Solver Limits" begin
        x0 = [0.0, 0.0, 0.0]
        v0 = [1.0e5, 0.0, 0.0]
        stateinit = [x0..., v0...]
        tspan = (0.0, 1.0e-9)
        dt = 1.0e-11
        param = prepare(; E = constant_E, B = gradient_B, species = Electron)
        prob = TraceProblem(stateinit, tspan, param)

        # maxiters limit (nt = 100)
        @test_throws ArgumentError solve(
            prob, Boris(); dt, maxiters = 50
        )

        # min_dt limit
        dt_too_small = eps(Float64) * 1.0e-9
        @test_throws ArgumentError solve(
            prob, Boris(); dt = dt_too_small
        )

        # Hyper Boris N parameter limit
        @test_throws ArgumentError MultistepBoris{1}()
        @test_throws ArgumentError MultistepBoris{3}(; n = 2)
    end

    @testset "EnsembleDistributed" begin
        pids = addprocs(2)
        try
            @everywhere pids using TestParticle
            @everywhere pids using StaticArrays
            # The fields live in the shared fixture module, which the workers
            # have to load as well to deserialize the problem.
            @everywhere pids include(joinpath(@__DIR__, "test_common.jl"))

            x0 = [0.0, 0.0, 0.0]
            v0 = [0.0, 1.0e5, 0.0]
            stateinit = [x0..., v0...]
            tspan = (0.0, 3.0e-8)
            dt = 3.0e-11
            param_dist = prepare(; B = uniform_B_strong, species = Electron)

            prob_dist = TraceProblem(
                stateinit, tspan, param_dist; prob_func = prob_func_vy_by_id
            )
            trajectories = 4
            saveat = 1000 * dt

            sols_serial = solve(
                prob_dist, Boris(), EnsembleSerial();
                dt, saveat, trajectories
            )
            @testset "Boris solvers reject what they would ignore" begin
                B_z(x) = SA[0.0, 0.0, 1.0e-8]
                u0 = [0.0, 0.0, 0.0, 1.0e5, 0.0, 0.0]
                tspan = (0.0, 1.0e-3)
                p = prepare(; B = B_z)

                rel = TraceProblem{RelativisticOrbit}(u0, tspan, p)
                fo = TraceProblem(u0, tspan, p)
                for alg in (
                        Vay(), AdaptiveVay(), HigueraCary(), AdaptiveHigueraCary(),
                    )
                    @test_throws ArgumentError solve(fo, alg; dt = 1.0e-4)
                    @test_throws ArgumentError solve(
                        fo, alg, EnsembleSerial(); dt = 1.0e-4
                    )
                    @test_throws ArgumentError solve(
                        fo, alg, CPU(); dt = 1.0e-4
                    )
                end

                custom = TraceProblem((u, p, t) -> zero(u), SVector{6}(u0), tspan, p)
                @test_throws ArgumentError solve(custom, Boris(); dt = 1.0e-4)

                forced = TraceProblem(
                    u0, tspan, prepare(; B = B_z, F = x -> SA[0.0, 0.0, Proton.m * 1.0e5])
                )
                sol_forced_b = solve(forced, Boris(); dt = 1.0e-4)
                sol_forced_ref = solve(forced, Vern7(); reltol = 1.0e-9, abstol = 1.0e-9)
                @test sol_forced_b.u[end] ≈ sol_forced_ref.u[end] rtol = 1.0e-4
                @test sol_forced_b.u[end][6] ≈ 100.0 rtol = 1.0e-4

                @test_throws ArgumentError solve(fo, Boris())

                hybrid = AdaptiveHybrid(; threshold = 0.1, dtmax = 1.0e-4)
                @test_throws ArgumentError solve(rel, hybrid)
                for bad in (custom, forced)
                    @test_throws ArgumentError solve(bad, hybrid)
                    via_cb = TraceProblem(u0, tspan, p; prob_func = (prob, ctx) -> bad)
                    @test_throws ArgumentError solve(via_cb, hybrid)
                end
                via_cb_custom = TraceProblem(u0, tspan, p; prob_func = (prob, ctx) -> custom)
                @test_throws ArgumentError solve(
                    via_cb_custom, Boris(), CPU(); dt = 1.0e-4
                )
                via_cb_model = TraceProblem(u0, tspan, p; prob_func = (prob, ctx) -> rel)
                @test_throws ArgumentError solve(
                    via_cb_model, Boris(), CPU(); dt = 1.0e-4
                )
                @test length(
                    solve(
                        via_cb_model, Boris(), CPU();
                        dt = 1.0e-4, u0 = reshape(u0, 1, 6)
                    ).u
                ) == 1
            end

            @testset "Boris" begin
                sols_dist = solve(
                    prob_dist, Boris(),
                    EnsembleDistributed();
                    dt, saveat, trajectories
                )

                @test length(sols_dist.u) == trajectories
                for i in 1:trajectories
                    @test sols_dist.u[i].u[end] ≈ sols_serial.u[i].u[end]
                end
            end
            @testset "SplitThreads" begin
                sols_split = solve(
                    prob_dist, Boris(),
                    EnsembleSplitThreads();
                    dt, saveat, trajectories
                )

                @test length(sols_split.u) == trajectories
                for i in 1:trajectories
                    @test sols_split.u[i].u[end] ≈ sols_serial.u[i].u[end]
                end
            end

            @testset "AdaptiveBoris" begin
                alg_adaptive = AdaptiveBoris(; safety = 0.1)

                sols_serial = solve(
                    prob_dist, alg_adaptive, EnsembleSerial(); trajectories
                )

                @testset "EnsembleDistributed" begin
                    sols_dist = solve(
                        prob_dist, alg_adaptive, EnsembleDistributed(); trajectories
                    )

                    @test length(sols_dist.u) == trajectories
                    for i in 1:trajectories
                        @test sols_dist.u[i].u[end] ≈ sols_serial.u[i].u[end]
                    end
                end

                @testset "EnsembleSplitThreads" begin
                    sols_split = solve(
                        prob_dist, alg_adaptive, EnsembleSplitThreads(); trajectories
                    )

                    @test length(sols_split.u) == trajectories
                    for i in 1:trajectories
                        @test sols_split.u[i].u[end] ≈ sols_serial.u[i].u[end]
                    end
                end
            end
        finally
            rmprocs(pids)
        end
    end

    @testset "Saveat" begin
        x0 = [0.0, 0.0, 0.0]
        v0 = [0.0, 1.0e5, 0.0]
        stateinit = [x0..., v0...]
        tspan = (0.0, 3.0e-8)
        dt = 3.0e-11
        param = prepare(; B = uniform_B_strong, species = Electron)
        prob = TraceProblem(stateinit, tspan, param)

        sol_all = solve(prob, Boris(); dt)

        # Requesting output at intermediate times must not change the
        # integration, only the saving.
        ts = collect(0.0:(3.0e-9):(3.0e-8))
        sol_at = solve(prob, Boris(); dt, saveat = ts)

        @test sol_at.t ≈ ts
        for (k, t) in enumerate(sol_at.t)
            @test sol_at.u[k] ≈ sol_all(t)
        end
    end

    @testset "Relativistic Boris Family" begin
        B0 = 1.0
        Bz_rel(x, t) = SA[0.0, 0.0, B0]
        p_si = prepare(; B = Bz_rel, species = Proton)

        β = 0.6
        v0 = β * TP.c
        γ0 = inv(sqrt(1 - β^2))
        u0_rel = SA[0.0, 0.0, 0.0, γ0 * v0, 0.0, 0.0]
        T_rel = γ0 * TP.get_gyroperiod(B0)
        prob_rel = TraceProblem{RelativisticOrbit}(u0_rel, (0.0, T_rel), p_si)
        sol_ref = solve(prob_rel, Vern7(); reltol = 1.0e-10, abstol = 1.0e-10)

        for alg in (
                Boris(), MultistepBoris2(; n = 2), MultistepBoris4(; n = 2),
                MultistepBoris6(; n = 2), Vay(), HigueraCary(),
            )
            sol = solve(prob_rel, alg; dt = T_rel / 400)
            @test sol.u[end][1:3] ≈ sol_ref.u[end][1:3] atol = 1.0e-3
            @test sol.u[end][4:6] ≈ sol_ref.u[end][4:6] rtol = 2.0e-4
            @test norm(TP.get_velocity(sol)[:, end]) ≈ v0 rtol = 1.0e-8
            E_hist = TP.get_energy(sol)
            @test E_hist[end] ≈ E_hist[1] rtol = 1.0e-8
        end

        for alg in (
                AdaptiveBoris(; safety = 0.01),
                AdaptiveMultistepBoris{4}(; n = 2, safety = 0.01),
                AdaptiveVay(; safety = 0.01),
                AdaptiveHigueraCary(; safety = 0.01),
            )
            sol = solve(prob_rel, alg)
            @test sol.u[end][1:3] ≈ sol_ref.u[end][1:3] atol = 1.0e-2
            @test sol.u[end][4:6] ≈ sol_ref.u[end][4:6] rtol = 3.0e-3
            @test length(sol.t) ≈ 101 atol = 2
        end

        # Normalized c = 1 force-free relativistic E × B drift
        vd = 0.85
        γd = inv(sqrt(1 - vd^2))
        p_norm = prepare(;
            E = (x, t) -> SA[0.0, vd, 0.0], B = Bz_rel, q = 1.0, m = 1.0, c = 1.0
        )
        u0_drift = SA[0.0, 0.0, 0.0, γd * vd, 0.0, 0.0]
        prob_drift = TraceProblem{RelativisticOrbit}(u0_drift, (0.0, 10.0), p_norm)
        for alg in (Vay(), HigueraCary())
            sol = solve(prob_drift, alg; dt = 0.5)
            @test sol.u[end][1] ≈ 10.0 * vd atol = 1.0e-11
            @test sol.u[end][2] ≈ 0.0 atol = 1.0e-11
        end

        # FullOrbit must remain non-relativistic even when p carries `c`.
        p_fo = prepare(; B = Bz_rel, q = 1.0, m = 1.0, c = 1.0)
        prob_fo = TraceProblem(SA[0.0, 0.0, 0.0, 0.8, 0.0, 0.0], (0.0, 2π), p_fo)
        sol_fo = solve(prob_fo, Boris(); dt = 2π / 200)
        @test hypot(sol_fo.u[end][1], sol_fo.u[end][2]) < 1.0e-3

        # EnsembleThreads
        sols_threads = solve(
            prob_drift, HigueraCary(), EnsembleThreads(); dt = 0.5, trajectories = 4
        )
        u_expected = SA[10.0 * vd, 0.0, 0.0, γd * vd, 0.0, 0.0]
        @test all(s -> s.u[end] ≈ u_expected, sols_threads.u)
    end

    @testset "Direct solve fast path integration" begin
        let r0 = SA[1.0, 0.0, 0.0], v0 = SA[0.0, 1.0, 0.1]
            u0 = vcat(r0, v0)
            tspan = (0.0, 10.0)
            bfield = TP.Field{false}(x -> SA[0.0, 0.0, 1.0e-8 * (1.0 + 0.05 * x[1])])
            efield = TP.Field{false}(x -> SA[1.0e-9, 0.0, 0.0])
            ffield = TP.Field{false}(x -> SA[0.0, 0.0, -Proton.m * 9.8])
            param = prepare(; E = efield, B = bfield, F = ffield, species = Proton)
            prob = TraceProblem(u0, tspan, param)

            alg_fx = MultistepBoris6(; n = 4)
            dt = 0.05
            noop_cb = DiscreteCallback((u, t, integrator) -> false, integrator -> nothing)
            sol_direct = @inferred solve(
                prob, alg_fx; dt, saveat = 0.5, isoutside = (u, p, t) -> u[1] > 1.0e4
            )
            sol_cb = solve(
                prob, alg_fx; dt, saveat = 0.5, callback = noop_cb
            )
            @test sol_direct.t ≈ sol_cb.t atol = 1.0e-13
            @test sol_direct.u ≈ sol_cb.u rtol = 1.0e-12

            alg_adp = AdaptiveMultistepBoris{6}(; n = 4, safety = 0.05)
            sol_adp = @inferred solve(
                prob, alg_adp; dtmax = 0.2, saveat = 0.5,
                isoutside = (u, p, t) -> u[1] > 1.0e4
            )
            @test sol_adp.retcode == TP.ReturnCode.Success
            @test sol_adp.u[end] ≈ sol_cb.u[end] rtol = 1.0e-4

            # ExitFate propagation on direct termination
            fate = Ref(TP.FATE_ACTIVE)
            sol_term = solve(
                prob, alg_fx; dt, isoutside = (u, p, t) -> t > 2.0, fate
            )
            @test sol_term.retcode == TP.ReturnCode.Terminated
            @test fate[] == TP.FATE_OUTSIDE

            # Magnetic-null dtmax starting where B = 0
            p_null = prepare(; B = TP.Field{false}(x -> SA[0.0, 0.0, 1.0e-8 * x[1]]))
            prob_null = TraceProblem(
                SA[0.0, 0.0, 0.0, 0.5, 0.0, 0.0], (0.0, 2.0), p_null
            )
            sol_null = solve(prob_null, alg_adp; dtmax = 0.1)
            @test sol_null.retcode == TP.ReturnCode.Success
            @test maximum(diff(sol_null.t)) <= 0.1 + 1.0e-12

            # Adaptive algorithm run with adaptive = false uses gyroperiod initial dt
            sol_fixed_adp = solve(prob, alg_adp; adaptive = false)
            dts_fixed = diff(sol_fixed_adp.t)
            @test sol_fixed_adp.retcode == TP.ReturnCode.Success
            @test all(
                d -> isapprox(d, dts_fixed[1]; rtol = 1.0e-10), dts_fixed[1:(end - 1)]
            )
            @test sol_fixed_adp.u[end] ≈ sol_cb.u[end] rtol = 1.0e-4

            # ForwardDiff wrt tspan endpoints preserves derivatives in adaptive mode
            let p_par = prepare(; B = TP.Field{false}(x -> SA[0.0, 0.0, 1.0e-8])),
                    vz = 2.5,
                    u0_par = SA[0.0, 0.0, 0.0, 0.0, 0.0, vz],
                    alg_fd = AdaptiveBoris(; safety = 0.1)
                end_z(t1) = solve(
                    TraceProblem(u0_par, (0.0, t1), p_par), alg_fd
                ).u[end][3]
                @test ForwardDiff.derivative(end_z, 2.0) ≈ vz rtol = 1.0e-12
                dt_step0 = 0.2π / (abs(p_par.q2m) * 1.0e-8)
                @test ForwardDiff.derivative(end_z, 3 * dt_step0) ≈ vz rtol = 1.0e-12

                start_z(t0) = solve(
                    TraceProblem(u0_par, (t0, 2.0), p_par), alg_fd
                ).u[end][3]
                @test ForwardDiff.derivative(start_z, 0.0) ≈ -vz rtol = 1.0e-12
            end

            # Direct fast path must dead-code-eliminate fallback OrdinaryDiffEqCore calls
            call_direct(h) = solve(prob, alg_fx; dt = h)
            ci, _ = only(Base.code_typed(call_direct, (Float64,); optimize = true))
            src = sprint(show, ci)
            @test !occursin("_fallback_solve_boris", src)
            @test !occursin("OrdinaryDiffEqCore", src)
        end
    end

    @testset "Backend validation and KA extension isolation" begin
        p_b = prepare(;
            E = zero_field, B = (x, t) -> SA[0.0, 0.0, 1.0e-8], q = 0.0, m = 1.0,
        )
        xv_b = [0.0 0.0 0.0 1.0 0.0 0.0; 0.0 0.0 0.0 2.0 0.0 0.0]
        det_b = TP.PlaneDetector(SA[0.5, 0.0, 0.0], SA[1.0, 0.0, 0.0])

        # Explicit :cpu host routing on custom host matrices
        ref_fc = TP.trace_first_crossing!(
            similar(xv_b), xv_b, p_b, (0.0, 2.0), 0.1, det_b, Boris()
        )
        host_b = _CustomHostMatrix(copy(xv_b), true)
        out_fc = TP.trace_first_crossing!(
            similar(xv_b), host_b, p_b, (0.0, 2.0), 0.1, det_b, Boris();
            backend = :cpu,
        )
        @test out_fc ≈ ref_fc

        ref_sub = TP.trace_boris_subcycled!(
            similar(xv_b), xv_b, p_b, 0.1, 0.0, 2, Boris()
        )
        out_sub = TP.trace_boris_subcycled!(
            similar(xv_b), host_b, p_b, 0.1, 0.0, 2, Boris(); backend = :cpu
        )
        @test out_sub ≈ ref_sub

        ref_col = TP.trace_boris_collisional!(
            similar(xv_b), xv_b, p_b, 0.1, 0.0, 2, TP.NoCollision(), Boris()
        )
        out_col = TP.trace_boris_collisional!(
            similar(xv_b), host_b, p_b, 0.1, 0.0, 2, TP.NoCollision(), Boris();
            backend = :cpu,
        )
        @test out_col ≈ ref_col

        # With KA loaded, invalid backend reports Unsupported backend (not missing KA)
        for fn in (
                () -> TP.trace_first_crossing!(
                    similar(xv_b), xv_b, p_b, (0.0, 2.0), 0.1, det_b, Boris();
                    backend = :gpu,
                ),
                () -> TP.trace_boris_subcycled!(
                    similar(xv_b), xv_b, p_b, 0.1, 0.0, 2, Boris(); backend = :gpu
                ),
                () -> TP.trace_boris_collisional!(
                    similar(xv_b), xv_b, p_b, 0.1, 0.0, 2, TP.NoCollision(), Boris();
                    backend = :gpu,
                ),
            )
            err = try
                fn()
                nothing
            catch e
                e
            end
            @test err isa ArgumentError
            msg = sprint(showerror, err)
            @test occursin("Unsupported backend", msg)
            @test !occursin("without KernelAbstractions.jl loaded", msg)
        end

        # _SameB wrapper and ZeroField CPU adaptation coverage
        sb_false = TP._SameB(TP.Field{false}(x -> SA[0.0, 0.0, 1.0]))
        sb_true = TP._SameB(TP.Field{true}((x, t) -> SA[0.0, 0.0, t]))
        @test sb_false(SA[0.0, 0.0, 0.0]) == SA[0.0, 0.0, 1.0]
        @test sb_false(SA[0.0, 0.0, 0.0], 2.0) == SA[0.0, 0.0, 1.0]
        @test sb_true(SA[0.0, 0.0, 0.0], 2.0) == SA[0.0, 0.0, 2.0]
        @test Adapt.adapt(nothing, sb_false) isa TP._SameB{false}
        @test BorisPushers.adapt_field_to_gpu(ZeroField(), CPU()) === ZeroField()

        # Subprocess without KernelAbstractions: rejects unknown storage & missing KA
        proj = Base.active_project()
        sub_code = """
        using TestParticle, BorisPushers
        const SA = TestParticle.SA
        loaded = Set(k.name for k in keys(Base.loaded_modules))
        for bad_mod in (
            "KernelAbstractions", "Atomix", "UnsafeAtomics",
            "BorisPushersKernelAbstractionsExt", "TestParticleBorisPushersKAExt",
        )
            @assert !(bad_mod in loaded)
        end
        struct _NoKAMatrix{T, M <: AbstractMatrix{T}} <: AbstractMatrix{T}
            data::M
            allow_scalar::Bool
        end
        Base.size(m::_NoKAMatrix) = size(m.data)
        function Base.getindex(m::_NoKAMatrix, i::Int, j::Int)
            m.allow_scalar || error("scalar indexing forbidden")
            return m.data[i, j]
        end
        function Base.setindex!(m::_NoKAMatrix, v, i::Int, j::Int)
            m.allow_scalar || error("scalar indexing forbidden")
            return (m.data[i, j] = v)
        end
        p = prepare(; B = (x, t) -> SA[0.0, 0.0, 1.0e-8], species = Electron)
        xv = [0.0 0.0 0.0 1.0 0.0 0.0]
        det = TestParticle.PlaneDetector(SA[0.5, 0.0, 0.0], SA[1.0, 0.0, 0.0])
        bad = _NoKAMatrix(xv, false)
        host = _NoKAMatrix(copy(xv), true)
        for fn in (
            () -> TestParticle.trace_first_crossing!(
                similar(xv), bad, p, (0.0, 2.0), 0.1, det, Boris()
            ),
            () -> TestParticle.trace_boris_subcycled!(
                similar(xv), bad, p, 0.1, 0.0, 2, Boris()
            ),
            () -> TestParticle.trace_boris_collisional!(
                similar(xv), bad, p, 0.1, 0.0, 2,
                TestParticle.NoCollision(), Boris(),
            ),
        )
            err = try; fn(); nothing; catch e; e; end
            @assert err isa ArgumentError
            msg = sprint(showerror, err)
            @assert occursin("without KernelAbstractions.jl loaded", msg)
        end
        TestParticle.trace_first_crossing!(
            similar(xv), host, p, (0.0, 2.0), 0.1, det, Boris(); backend = :cpu
        )
        TestParticle.trace_boris_subcycled!(
            similar(xv), host, p, 0.1, 0.0, 2, Boris(); backend = :cpu
        )
        TestParticle.trace_boris_collisional!(
            similar(xv), host, p, 0.1, 0.0, 2, TestParticle.NoCollision(), Boris();
            backend = :cpu,
        )
        err_gpu = try
            TestParticle.trace_first_crossing!(
                similar(xv), xv, p, (0.0, 2.0), 0.1, det, Boris(); backend = :gpu
            )
            nothing
        catch e
            e
        end
        @assert err_gpu isa ArgumentError
        msg_gpu = sprint(showerror, err_gpu)
        @assert occursin("without KernelAbstractions.jl loaded", msg_gpu)
        println("NO_KA_SUBPROCESS_OK")
        """
        out_subproc = read(
            `$(Base.julia_cmd()) --startup-file=no --project=$proj -e $sub_code`, String
        )
        @test occursin("NO_KA_SUBPROCESS_OK", out_subproc)
    end

    @testset "Direct Boris preallocation" begin
        let
            param = prepare(; B = unit_Bz, q = 1.0, m = 1.0)
            u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
            T = 2π
            dt = T / 12
            prob = TraceProblem(u0, (0.0, 400 * T), param)

            sol_all = solve(prob, Boris(); dt)
            alloc_all = @allocated solve(prob, Boris(); dt)
            sol_end = solve(prob, Boris(); dt, save_everystep = false)
            alloc_end = @allocated solve(prob, Boris(); dt, save_everystep = false)

            @test length(sol_all.t) == 4801
            @test length(sol_end.t) == 2
            @test alloc_all < 320_000
            @test alloc_end < 4_096

            sol_custom = solve(prob, Boris(); dt, isoutside = (u, p, t) -> false)
            @test sol_custom.u[end] == sol_all.u[end]
        end
    end
end

end # module test_boris
