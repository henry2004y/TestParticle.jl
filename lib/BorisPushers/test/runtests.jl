using Test
using BorisPushers
using StaticArrays
using LinearAlgebra: norm

struct _CustomMatrix{T, M <: AbstractMatrix{T}} <: AbstractMatrix{T}
    data::M
    allow_scalar::Bool
end
Base.size(m::_CustomMatrix) = size(m.data)
function Base.getindex(m::_CustomMatrix, i::Int, j::Int)
    m.allow_scalar || error("scalar indexing forbidden")
    return m.data[i, j]
end
function Base.setindex!(m::_CustomMatrix, v, i::Int, j::Int)
    m.allow_scalar || error("scalar indexing forbidden")
    return (m.data[i, j] = v)
end

@testset "KernelAbstractions weakdep isolation" begin
    let loaded = Set(k.name for k in keys(Base.loaded_modules))
        for pkg in (
                "KernelAbstractions", "Atomix", "UnsafeAtomics",
                "BorisPushersKernelAbstractionsExt",
            )
            @test !(pkg in loaded)
        end
        p_iso = (;
            q2m = 1.0, E = (r, t) -> SA[0.0, 0.0, 0.0], B = (r, t) -> SA[0.0, 0.0, 1.0],
        )
        prob_iso = ODEProblem(
            (u, p, t) -> u, SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p_iso
        )
        sol_iso = solve(prob_iso, Boris(), EnsembleKernel(); dt = 0.1, trajectories = 2)
        @test length(sol_iso.u) == 2
        sol_cpu_sym = solve(
            prob_iso, Boris(), EnsembleKernel(:cpu); dt = 0.1, trajectories = 2
        )
        @test sol_cpu_sym.u[1].u[end] ≈ sol_iso.u[1].u[end]
        xv_iso = [0.0 0.0 0.0 1.0 0.0 0.0; 0.0 0.0 0.0 2.0 0.0 0.0]
        xv_iso_out = similar(xv_iso)
        trace_boris!(xv_iso_out, xv_iso, p_iso, 0.1, 0.0, 5, Boris())
        @test xv_iso_out[1, 1] > 0.0

        # Unknown AbstractMatrix without KA is rejected before entering the CPU loop
        bad_mat = _CustomMatrix(xv_iso, false)
        err_stor = try
            trace_boris!(similar(xv_iso), bad_mat, p_iso, 0.1, 0.0, 5, Boris())
            nothing
        catch e
            e
        end
        @test err_stor isa ArgumentError
        @test occursin("without KernelAbstractions.jl loaded", sprint(showerror, err_stor))

        # Explicit host selection allows custom host matrices without KA
        host_mat = _CustomMatrix(copy(xv_iso), true)
        out_cpu_sym = similar(xv_iso)
        trace_boris!(out_cpu_sym, host_mat, p_iso, 0.1, 0.0, 5, Boris(); backend = :cpu)
        @test out_cpu_sym ≈ xv_iso_out
        out_cpu_val = similar(xv_iso)
        trace_boris!(
            out_cpu_val, host_mat, p_iso, 0.1, 0.0, 5, Boris(); backend = Val(:cpu)
        )
        @test out_cpu_val ≈ xv_iso_out

        # Inactive extension error mentions KernelAbstractions.jl
        err_tb = try
            trace_boris!(
                similar(xv_iso), xv_iso, p_iso, 0.1, 0.0, 5, Boris(); backend = :gpu
            )
            nothing
        catch e
            e
        end
        @test err_tb isa ArgumentError
        @test occursin("without KernelAbstractions.jl loaded", sprint(showerror, err_tb))

        # EnsembleKernel(:gpu) validates backend before calling prob_func or fields
        pf_calls = Ref(0)
        b_calls = Ref(0)
        p_cnt = (;
            q2m = 1.0,
            E = (r, t) -> (b_calls[] += 1; SA[0.0, 0.0, 0.0]),
            B = (r, t) -> (b_calls[] += 1; SA[0.0, 0.0, 1.0]),
        )
        eprob_cnt = EnsembleProblem(
            ODEProblem((u, p, t) -> u, SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p_cnt);
            prob_func = (pr, i, repeat) -> (pf_calls[] += 1; pr),
        )
        err_ek = try
            solve(eprob_cnt, Boris(), EnsembleKernel(:gpu); dt = 0.1, trajectories = 2)
            nothing
        catch e
            e
        end
        @test err_ek isa ArgumentError
        @test occursin("without KernelAbstractions.jl loaded", sprint(showerror, err_ek))
        @test pf_calls[] == 0
        @test b_calls[] == 0
    end
end

using KernelAbstractions

struct CustomParam{E, B}
    q2m::Float64
    m::Float64
    E::E
    B::B
end

@testset "step API" include("test_step_api.jl")
@testset "direct solve" include("test_direct_solve.jl")
@testset "callbacks" include("test_callbacks.jl")

@testset "BorisPushers.jl" begin
    # Definitions
    constant_Ey(x, t) = SA[0.0, 1.0, 0.0]
    constant_Bz(x, t) = SA[0.0, 0.0, 1.0]
    ZeroField() = (x, t) -> SA[0.0, 0.0, 0.0]

    dummy_f(u, p, t) = u # ODEProblem requires an f, but Boris uses p directly

    @testset "E cross B drift - Standard Boris" begin
        # E = (0, 1, 0), B = (0, 0, 1)
        # Analytic solution: particle moves at constant velocity v_drift = (1, 0, 0)
        param = (; q2m = 1.0, E = constant_Ey, B = constant_Bz)
        u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        tspan = (0.0, 10.0)
        prob = ODEProblem(dummy_f, u0, tspan, param)

        dt = 0.1
        # Test standard Boris
        sol_boris = solve(prob, Boris(); dt)
        @test sol_boris.u[end][1] ≈ 10.0 atol = 1.0e-6
        @test sol_boris.u[end][4] ≈ 1.0 atol = 1.0e-6
    end

    @testset "E cross B drift - Multistep Boris" begin
        param = (; q2m = 1.0, E = constant_Ey, B = constant_Bz)
        u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        tspan = (0.0, 10.0)
        prob = ODEProblem(dummy_f, u0, tspan, param)

        dt = 0.1
        sol_multi_2 = solve(prob, MultistepBoris2(n = 2); dt)
        @test sol_multi_2.u[end][1] ≈ 10.0 atol = 1.0e-6
        @test sol_multi_2.u[end][4] ≈ 1.0 atol = 1.0e-6

        # Test Hyper Boris N=4
        sol_hyper_4 = solve(prob, MultistepBoris4(n = 2); dt)
        @test sol_hyper_4.u[end][1] ≈ 10.0 atol = 1.0e-6
    end

    @testset "Gyrating particle" begin
        param_gyro = (; q2m = 1.0, E = ZeroField(), B = constant_Bz)
        u0_gyro = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        prob_gyro = ODEProblem(dummy_f, u0_gyro, (0.0, 2π), param_gyro)

        # After one period, should return to origin
        sol_1step_gyro = solve(prob_gyro, MultistepBoris2(n = 1); dt = 0.1)
        @test hypot(@views sol_1step_gyro.u[end][1:3]...) < 0.02

        sol_hyper_6_gyro = solve(prob_gyro, MultistepBoris6(n = 4); dt = 0.1)
        @test hypot(@views sol_hyper_6_gyro.u[end][1:3]...) < 0.02
    end

    @testset "Adaptive Boris" begin
        # The electron-like setup below keeps the E cross B drift comparable to
        # the particle speed. In a drift-dominated regime the kinetic and
        # potential energies nearly cancel, which amplifies the energy error and
        # makes a relative tolerance on the total energy meaningless.
        q2m = -1.75882001076e11
        m = 9.1093837015e-31
        constant_E(x, t) = SA[0.0, 1.0e5, 0.0]
        gradient_B(x, t) = SA[0.0, 0.0, 0.01 * (1.0 + x[1])]
        param = (; q2m, E = constant_E, B = gradient_B)

        u0 = SA[0.0, 0.0, 0.0, 1.0e7, 0.0, 0.0]
        safety = 0.1
        tperiod = 2π / (abs(q2m) * 0.01)
        tspan = (0.0, 200 * tperiod)
        prob = ODEProblem(dummy_f, u0, tspan, param)

        init_Bmag = norm(gradient_B(u0[1:3], 0.0))
        dt_init = safety * 2π / (abs(q2m) * init_Bmag)

        sol = solve(prob, AdaptiveBoris(safety = safety); dt = dt_init)

        # Check if step sizes are not uniform (hence adapted)
        dts = diff(sol.t)
        @test !all(y -> isapprox(y, dts[1], rtol = 1.0e-5), dts)
        @test sol.t[end] ≈ tspan[2]

        # Energy conservation check
        total_energy(u) = 0.5 * m * norm(u[4:6])^2 + (q2m * m) * (-1.0e5 * u[2])
        E_start = total_energy(sol.u[1])
        E_end = total_energy(sol.u[end])
        @test isapprox(E_end, E_start, rtol = 1.0e-3)
    end

    @testset "Nonzero tspan[1]" begin
        # B field that is only present when t > 5
        B_field(r, t) = t > 5 ? SA[0.0, 0.0, 0.01] : SA[0.0, 0.0, 0.0]
        E_field(r, t) = SA[0.0, 0.0, 0.0]

        param = (; q2m = -1.0e11, E = E_field, B = B_field)

        # Start at t=10. If absolute time is used, B should be 0.01.
        tspan = (10.0, 10.0 + 1.0e-7)
        dt = 1.0e-9
        u0 = SA[0.0, 0.0, 0.0, 1.0e5, 0.0, 0.0]
        prob = ODEProblem(dummy_f, u0, tspan, param)

        # Standard Boris
        sol_boris = solve(prob, Boris(); dt = dt)
        # If B was 0.01, vx should have deviated from initial 1.0e5
        @test abs(sol_boris.u[end][4] - 1.0e5) > 1.0e-4

        # Adaptive Boris
        sol_adaptive = solve(prob, AdaptiveBoris(safety = 0.1); dt = dt)
        @test abs(sol_adaptive.u[end][4] - 1.0e5) > 1.0e-4
    end

    @testset "SciML Output saving flags" begin
        # Setup
        x0 = [0.0, 0.0, 0.0]
        v0 = [0.0, 1.0e5, 0.0]
        stateinit = [x0..., v0...]
        tspan = (0.0, 3.0e-8)
        dt = 3.0e-11

        zero_E(x, t) = SA[0.0, 0.0, 0.0]
        uniform_B(x, t) = SA[0.0, 0.0, 0.01]
        param = (; q2m = -1.0e11, E = zero_E, B = uniform_B)
        prob = ODEProblem(dummy_f, stateinit, tspan, param)

        # Baseline: save_everystep=true (default)
        sol = solve(prob, Boris(); dt)
        @test length(sol.t) == 1001 # 3e-8 / 3e-11 = 1000 steps + start

        # Scenario 2: Only final state
        sol = solve(prob, Boris(); dt, save_everystep = false, save_start = false, save_on = false)
        @test length(sol.t) == 1
        @test sol.t[1] ≈ tspan[2]

        # Scenario 3: Start and End
        sol = solve(prob, Boris(); dt, save_everystep = false, save_start = true, save_on = false)
        @test length(sol.t) == 2
        @test sol.t[1] == tspan[1]
        @test sol.t[end] ≈ tspan[2]

        # Multistep Boris test flags
        sol_ms = solve(prob, MultistepBoris2(n = 2); dt, save_everystep = false, save_start = true, save_on = false)
        @test length(sol_ms.t) == 2
        @test sol_ms.t[1] == tspan[1]
        @test sol_ms.t[end] ≈ tspan[2]
    end

    @testset "Custom parameter container" begin
        # The solvers must not depend on the type of `p`, only on its properties.
        param = CustomParam(1.0, 1.0, constant_Ey, constant_Bz)
        u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        prob = ODEProblem(dummy_f, u0, (0.0, 10.0), param)

        sol = solve(prob, Boris(); dt = 0.1)
        @test sol.u[end][1] ≈ 10.0 atol = 1.0e-6
        @test sol.u[end][4] ≈ 1.0 atol = 1.0e-6

        sol_ms = solve(prob, MultistepBoris4(n = 2); dt = 0.1)
        @test sol_ms.u[end][1] ≈ 10.0 atol = 1.0e-6
    end

    @testset "In-place problem" begin
        # A mutable initial condition runs on the mutable cache instead of the
        # constant one; both have to reach the same trajectory.
        param = (; q2m = 1.0, E = constant_Ey, B = constant_Bz)
        u0 = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        prob = ODEProblem(
            ODEFunction{true}((du, u, p, t) -> nothing), u0, (0.0, 10.0), param
        )

        sol = solve(prob, Boris(); dt = 0.1)
        @test sol.u[end][1] ≈ 10.0 atol = 1.0e-6
        @test sol.u[end][4] ≈ 1.0 atol = 1.0e-6

        sol_ms = solve(prob, MultistepBoris4(n = 2); dt = 0.1)
        @test sol_ms.u[end][1] ≈ 10.0 atol = 1.0e-6

        sol_adaptive = solve(prob, AdaptiveBoris(safety = 0.1); dt = 0.1)
        @test sol_adaptive.u[end][1] ≈ 10.0 atol = 1.0e-6
    end

    @testset "adaptive keyword" begin
        # `adaptive` is the switch between fixed and adaptive stepping, as it is
        # for any other SciML solver.
        param = (; q2m = 1.0, E = ZeroField(), B = constant_Bz)
        u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        prob = ODEProblem(dummy_f, u0, (0.0, 2π), param)

        # Adaptive by default.
        sol = solve(prob, AdaptiveBoris(safety = 0.1); dt = 0.1)
        @test !all(y -> isapprox(y, diff(sol.t)[1], rtol = 1.0e-5), diff(sol.t))

        # An adaptive algorithm can be run with a fixed time step. The final step
        # is trimmed to land on the end of the time span, so it is excluded.
        sol = solve(prob, AdaptiveBoris(safety = 0.1); dt = 0.1, adaptive = false)
        dts = diff(sol.t)
        @test all(y -> isapprox(y, 0.1, rtol = 1.0e-10), dts[1:(end - 1)])
        @test sol.t[end] ≈ 2π

        # A fixed step algorithm refuses a request for adaptivity.
        @test_throws ArgumentError solve(prob, Boris(); dt = 0.1, adaptive = true)
    end

    @testset "saveat" begin
        param = (; q2m = 1.0, E = ZeroField(), B = constant_Bz)
        u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        prob = ODEProblem(dummy_f, u0, (0.0, 2π), param)
        dt = 0.1

        sol_all = solve(prob, Boris(); dt)

        # Asking for output at intermediate times must not change the
        # integration: the steps are the same, only the saving differs. This is
        # the property that made `saveat` unusable before the dense output
        # existed, since it errored out trying to build a Hermite interpolant.
        saveat = 0.3:0.3:6.0
        sol_at = solve(prob, Boris(); dt, saveat)

        @test sol_at.t ≈ collect(saveat)

        # The trajectory is unchanged, so every saved value agrees with the
        # every-step solution interpolated at the same time.
        for (k, t) in enumerate(sol_at.t)
            @test sol_at.u[k] ≈ sol_all(t)
        end

        # An interval is accepted as well. SciML samples it across the whole
        # time span, so its grid is not the same as the collection above.
        sol_interval = solve(prob, Boris(); dt, saveat = 0.3)
        @test length(sol_interval.t) > length(saveat)
        for (k, t) in enumerate(sol_interval.t)
            @test sol_interval.u[k] ≈ sol_all(t)
        end
    end

    @testset "save_everystep=false lazy node velocity" begin
        param = (; q2m = 1.0, E = constant_Ey, B = constant_Bz)
        u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        prob = ODEProblem(dummy_f, u0, (0.0, 10.0), param)
        dt = 0.1

        sol_full = solve(prob, Boris(); dt, save_everystep = true)
        sol_lazy = solve(prob, Boris(); dt, save_everystep = false)

        @test length(sol_lazy.u) == 2
        @test sol_lazy.t[1] == 0.0
        @test sol_lazy.t[end] ≈ 10.0
        @test sol_lazy.u[1] == sol_full.u[1]
        @test sol_lazy.u[end] == sol_full.u[end]

        sol_multi_full = solve(prob, MultistepBoris2(n = 2); dt, save_everystep = true)
        sol_multi_lazy = solve(prob, MultistepBoris2(n = 2); dt, save_everystep = false)
        @test sol_multi_lazy.u[end] == sol_multi_full.u[end]

        u0_mut = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        prob_mut = ODEProblem(dummy_f, u0_mut, (0.0, 10.0), param)
        sol_mut_full = solve(prob_mut, Boris(); dt, save_everystep = true)
        sol_mut_lazy = solve(prob_mut, Boris(); dt, save_everystep = false)
        @test sol_mut_lazy.u[end] == sol_mut_full.u[end]
    end

    @testset "Backend execution (GPU kernel)" begin
        param = (; q2m = 1.0, E = constant_Ey, B = constant_Bz)
        u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        prob = ODEProblem(dummy_f, u0, (0.0, 10.0), param)
        dt = 0.1
        backend = CPU()

        sol_device = solve(prob, Boris(), backend; dt, trajectories = 1, saveat = 1.0).u[1]
        sol_loop = solve(prob, Boris(); dt, saveat = 1.0)

        @test length(sol_device.u) == length(sol_loop.u)
        @test sol_device.t ≈ sol_loop.t
        @test sol_device.u[end] ≈ sol_loop.u[end] atol = 1.0e-10

        # EnsembleKernel API
        ens = EnsembleKernel(backend)
        @test ens.pin === nothing
        sol_ens = solve(prob, Boris(), ens; dt, trajectories = 1, saveat = 1.0).u[1]
        @test sol_ens.u[end] ≈ sol_loop.u[end] atol = 1.0e-10

        ens_pin = EnsembleKernel(backend; pin = true)
        @test ens_pin.pin == true
        sol_pin_raw = solve(
            prob, Boris(), ens_pin; dt, trajectories = 2, raw_output = true
        )
        @test size(sol_pin_raw.u, 1) == 2

        # Automatic pin heuristic checks
        @test BorisPushers._should_pin(CPU(), nothing, true, 200_000) == false
        @test BorisPushers._should_pin(backend, nothing, false, 200_000) == false
        @test BorisPushers._should_pin(backend, nothing, true, 10_000) == false
        if !(backend isa CPU)
            @test BorisPushers._should_pin(backend, nothing, true, 200_000) == true
        end
        @test BorisPushers._should_pin(backend, false, true, 200_000) == false
        @test BorisPushers._should_pin(backend, true, false, 10) == true

        # Unaligned saveat and save_start = false
        sol_unaligned = solve(
            prob, Boris(), backend;
            dt = 0.1, trajectories = 1, saveat = 0.25, save_start = false
        ).u[1]
        sol_unaligned_ref = solve(
            prob, Boris();
            dt = 0.1, saveat = 0.25, save_start = false
        )
        @test sol_unaligned.t ≈ sol_unaligned_ref.t
        for k in eachindex(sol_unaligned.t)
            @test sol_unaligned.u[k] ≈ sol_unaligned_ref.u[k] atol = 1.0e-10
        end

        # prob_func, output_func, reduction with EnsembleProblem
        prob_func = (p, ctx) -> remake(p; u0 = SA[0.0, 0.0, 0.0, Float64(ctx.sim_id), 0.0, 0.0])
        output_func = (sol, i) -> (sol.u[1][4], false)
        reduction = (u, batch, I) -> (append!(u === nothing ? Float64[] : u, batch), false)
        eprob = EnsembleProblem(prob; prob_func, output_func, reduction)
        sol_reduced = solve(eprob, Boris(), ens; dt, trajectories = 3)
        @test sol_reduced.u == [1.0, 2.0, 3.0]

        # Custom parameter on backend path
        custom_p = CustomParam(1.0, 1.0, constant_Ey, constant_Bz)
        prob_custom = ODEProblem(dummy_f, u0, (0.0, 1.0), custom_p)
        sol_custom = solve(prob_custom, Boris(), backend; dt = 0.1, trajectories = 1).u[1]
        @test sol_custom.u[end][1] ≈ 1.0 atol = 1.0e-6

        # Out-of-domain termination on the backend path. A step of 0.125 is exact
        # in binary, so x = 0.5 lands on the fourth step and the fifth is the one
        # that leaves the domain.
        ballistic = (x, t) -> SA[0.0, 0.0, 0.0]
        param_ball = (; q2m = 1.0, E = ballistic, B = ballistic)
        prob_ball = ODEProblem(
            dummy_f, SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 10.0), param_ball
        )
        outside(u, p, t) = u[1] > 0.5

        sol_out = solve(
            prob_ball, Boris(), backend; dt = 0.125, isoutside = outside, trajectories = 1
        ).u[1]
        # The step that left the domain is rolled back, so the trace ends at the
        # last state inside it.
        @test sol_out.retcode == SciMLBase.ReturnCode.Terminated
        @test sol_out.t[end] ≈ 0.5
        @test sol_out.u[end][1] ≈ 0.5
        @test all(u -> u[1] <= 0.5, sol_out.u)

        # A trace that stays inside is untouched by the check.
        sol_in = solve(
            prob_ball, Boris(), backend;
            dt = 0.125, isoutside = (u, p, t) -> false, trajectories = 1
        ).u[1]
        @test sol_in.retcode == SciMLBase.ReturnCode.Success
        @test sol_in.t[end] ≈ 10.0
        @test sol_in.u[end] ≈ solve(prob_ball, Boris(); dt = 0.125).u[end]

        # Raw output flags the terminated traces and freezes their last state.
        raw_out = solve(
            prob_ball, Boris(), backend; dt = 0.125, isoutside = outside,
            trajectories = 1, raw_output = true
        )
        @test raw_out.terminated == [true]
        @test raw_out.u[1, 1, 5] ≈ 0.5
        @test raw_out.u[1, 1, end] ≈ 0.5

        raw_in = solve(
            prob_ball, Boris(), backend;
            dt = 0.125, isoutside = (u, p, t) -> false, trajectories = 1, raw_output = true
        )
        @test raw_in.terminated == [false]
        @test raw_in.u[1, 1, end] ≈ 10.0

        # Adaptive solvers have no GPU path
        @test_throws ArgumentError solve(prob, AdaptiveBoris(), backend; dt, trajectories = 1)
        @test_throws ArgumentError solve(prob, AdaptiveMultistepBoris{4}(), backend; dt, trajectories = 1)
    end

    @testset "Constructor input validation" begin
        @test_throws ArgumentError MultistepBoris{1}(n = 1)
        @test_throws ArgumentError MultistepBoris{2}(n = 0)
        @test_throws ArgumentError MultistepBoris{2}(n = -1)
        @test_throws ArgumentError AdaptiveBoris(safety = 0.0)
        @test_throws ArgumentError AdaptiveBoris(safety = -0.1)
        @test_throws ArgumentError AdaptiveMultistepBoris{3}(n = 1, safety = 0.1)
        @test_throws ArgumentError AdaptiveMultistepBoris{4}(n = 0, safety = 0.1)
        @test_throws ArgumentError AdaptiveMultistepBoris{4}(n = 1, safety = -0.1)
    end

    @testset "Float32 preservation across algorithms" begin
        u0_f32 = SA[0.0f0, 0.0f0, 0.0f0, 1.0f0, 0.0f0, 0.0f0]
        p_f32 = (; q2m = 1.0f0, E = constant_Ey, B = constant_Bz)
        prob_f32 = ODEProblem(dummy_f, u0_f32, (0.0f0, 1.0f0), p_f32)
        dt_f32 = 0.1f0

        algs = (
            Boris(),
            MultistepBoris2(n = 2),
            MultistepBoris4(n = 2),
            MultistepBoris6(n = 2),
            AdaptiveBoris(safety = 0.1f0),
            AdaptiveMultistepBoris{4}(n = 2, safety = 0.1f0),
        )
        for alg in algs
            sol = solve(prob_f32, alg; dt = dt_f32)
            @test eltype(sol.u[1]) === Float32
            @test eltype(sol.t) === Float32
        end
    end

    @testset "Relativistic Boris, Vay, and Higuera-Cary" begin
        # Cyclotron motion with normalized c = 1, q/m = 1, Bz = 1:
        # v0 = 0.8c -> γ = 5/3, relativistic gyroperiod T_g = 2π γ.
        c0 = 1.0
        β = 0.8
        γ0 = inv(sqrt(1 - β^2))
        u_mag = γ0 * β
        T_g = 2π * γ0
        param_gyro = (; q2m = 1.0, E = ZeroField(), B = constant_Bz, c = c0)
        u0_gyro = SA[0.0, 0.0, 0.0, u_mag, 0.0, 0.0]
        prob_gyro = ODEProblem(dummy_f, u0_gyro, (0.0, T_g), param_gyro)

        for alg in (
                Boris(), MultistepBoris2(; n = 2), MultistepBoris4(; n = 2),
                MultistepBoris6(; n = 2), Vay(), HigueraCary(),
            )
            sol = solve(prob_gyro, alg; dt = T_g / 200)
            @test hypot(sol.u[end][1], sol.u[end][2], sol.u[end][3]) < 1.0e-2
            @test norm(sol.u[end][4:6]) ≈ u_mag rtol = 1.0e-11
        end

        # Force-free relativistic ExB drift: E = -v_d × B = (0, vd, 0) for v_d = (vd, 0, 0).
        # Vay and HigueraCary cancel E + v × B identically at arbitrary time step dt.
        vd = 0.9
        γd = inv(sqrt(1 - vd^2))
        ud = γd * vd
        E_exb(x, t) = SA[0.0, vd, 0.0]
        param_exb = (; q2m = 1.0, E = E_exb, B = constant_Bz, c = c0)
        u0_exb = SA[0.0, 0.0, 0.0, ud, 0.0, 0.0]
        prob_exb = ODEProblem(dummy_f, u0_exb, (0.0, 10.0), param_exb)

        for alg in (Vay(), HigueraCary())
            sol = solve(prob_exb, alg; dt = 0.5)
            @test sol.u[end][1] ≈ 10.0 * vd atol = 1.0e-11
            @test sol.u[end][2] ≈ 0.0 atol = 1.0e-11
            @test sol.u[end][4:6] ≈ SA[ud, 0.0, 0.0] atol = 1.0e-11
        end
        sol_boris_exb = solve(prob_exb, Boris(); dt = 0.5)
        @test abs(sol_boris_exb.u[end][2]) > 1.0e-3

        # Adaptive relativistic gyroperiod stepping scales with γ / B
        gradient_B_rel(x, t) = SA[0.0, 0.0, 1.0 + 0.1 * x[1]]
        param_grad = (; q2m = 1.0, E = ZeroField(), B = gradient_B_rel, c = c0)
        prob_grad = ODEProblem(dummy_f, u0_gyro, (0.0, 2 * T_g), param_grad)
        for alg in (
                AdaptiveBoris(; safety = 0.05),
                AdaptiveMultistepBoris{4}(; n = 2, safety = 0.05),
                AdaptiveVay(; safety = 0.05),
                AdaptiveHigueraCary(; safety = 0.05),
            )
            dt_init = 0.05 * 2π * γ0
            sol_adp = solve(prob_grad, alg; dt = dt_init)
            @test sol_adp.t[end] ≈ 2 * T_g
            @test norm(sol_adp.u[end][4:6]) ≈ u_mag rtol = 1.0e-11
            dts = diff(sol_adp.t)
            @test !all(y -> isapprox(y, dts[1]; rtol = 1.0e-6), dts)
        end

        # EnsembleKernel execution for relativistic pushers
        backend = CPU()
        for alg in (Boris(), MultistepBoris4(; n = 2), Vay(), HigueraCary())
            sol_kern = solve(
                prob_exb, alg, backend; dt = 0.25, trajectories = 1, saveat = 2.0
            ).u[1]
            sol_cpu = solve(prob_exb, alg; dt = 0.25, saveat = 2.0)
            @test sol_kern.u[end] ≈ sol_cpu.u[end] atol = 1.0e-10
        end

        # Validation & Float32 preservation
        @test_throws ArgumentError AdaptiveVay(; safety = 0.0)
        @test_throws ArgumentError AdaptiveHigueraCary(; safety = -0.1)
        param_nr = (; q2m = 1.0, E = ZeroField(), B = constant_Bz)
        prob_nr = ODEProblem(dummy_f, u0_gyro, (0.0, 1.0), param_nr)
        @test_throws ArgumentError solve(prob_nr, Vay(); dt = 0.1)
        @test_throws ArgumentError solve(prob_nr, HigueraCary(); dt = 0.1)

        p_rel32 = (; q2m = 1.0f0, E = ZeroField(), B = constant_Bz, c = 1.0f0)
        u0_rel32 = SA[0.0f0, 0.0f0, 0.0f0, 1.0f0, 0.0f0, 0.0f0]
        prob_rel32 = ODEProblem(dummy_f, u0_rel32, (0.0f0, 1.0f0), p_rel32)
        for alg in (
                Vay(), HigueraCary(),
                AdaptiveVay(; safety = 0.1f0), AdaptiveHigueraCary(; safety = 0.1f0),
            )
            sol32 = solve(prob_rel32, alg; dt = 0.1f0)
            @test eltype(sol32.u[1]) === Float32
            @test eltype(sol32.t) === Float32
        end
    end

    @testset "eval_fields hook" begin
        E_eval, B_eval = BorisPushers.eval_fields(
            constant_Ey, constant_Bz, SA[0.0, 0.0, 0.0], 0.0
        )
        @test E_eval == SA[0.0, 1.0, 0.0]
        @test B_eval == SA[0.0, 0.0, 1.0]
    end

    @testset "trace_boris and trace_boris!" begin
        param = (; q2m = 1.0, E = constant_Ey, B = constant_Bz, c = 2.0)
        r0 = SA[0.1, -0.2, 0.3]
        v0 = SA[0.8, 0.2, -0.1]
        dt = 0.05
        nt = 40
        t0 = 0.0
        u0 = vcat(r0, v0)
        prob = ODEProblem(dummy_f, u0, (t0, t0 + nt * dt), param)

        for alg in (
                Boris(), MultistepBoris2(; n = 2), MultistepBoris4(; n = 2),
                MultistepBoris6(; n = 2), Vay(), HigueraCary(),
            )
            sol = solve(prob, alg; dt, save_everystep = false, save_start = false)
            r_end, v_end = trace_boris(r0, v0, param, dt, t0, nt, alg)
            @test vcat(r_end, v_end) ≈ sol.u[end] rtol = 1.0e-13
        end

        trace_boris(r0, v0, param, dt, t0, 10, Boris())
        @test @allocated(trace_boris(r0, v0, param, dt, t0, 100, Boris())) == 0
        @test trace_boris(r0, v0, param, dt, t0, 0, Boris()) == (r0, v0)
        @test_throws ArgumentError trace_boris(r0, v0, param, dt, t0, -1, Boris())

        xv_in = [0.1 -0.2 0.3 0.8 0.2 -0.1; -0.5 0.4 0.0 0.3 -0.6 0.2]
        xv_out = similar(xv_in)
        trace_boris!(xv_out, xv_in, param, dt, t0, nt, Boris())
        for i in 1:2
            ri, vi = trace_boris(xv_in[i, 1:3], xv_in[i, 4:6], param, dt, t0, nt, Boris())
            @test xv_out[i, 1:3] ≈ collect(ri)
            @test xv_out[i, 4:6] ≈ collect(vi)
        end
        # Aliased in-place update (both CPU and KA kernel)
        xv_alias = copy(xv_in)
        trace_boris!(xv_alias, xv_alias, param, dt, t0, nt, Boris())
        @test xv_alias ≈ xv_out
        xv_ka = copy(xv_in)
        ka_ext = Base.get_extension(BorisPushers, :BorisPushersKernelAbstractionsExt)
        ka_ext._trace_boris_kernel!(CPU(), 2)(
            xv_ka, xv_ka, param, dt, t0, nt, Boris(); ndrange = size(xv_ka, 1)
        )
        KernelAbstractions.synchronize(CPU())
        @test xv_ka ≈ xv_out

        # prob_func called once per particle and placeholder prob.u0 never evaluated
        calls_small = zeros(Int, 5)
        B_guard(r, t) = r[1] < 0.5 ?
            throw(ErrorException("placeholder prob.u0 evaluated")) :
            constant_Bz(r, t)
        prob_guard = ODEProblem(
            dummy_f, SA[0.0, 0.0, 0.0, 0.0, 0.0, 0.0], (0.0, 1.0),
            (; q2m = 1.0, E = constant_Ey, B = B_guard)
        )
        eprob_once = EnsembleProblem(
            prob_guard;
            prob_func = (pr, ctx) -> (
                calls_small[ctx.sim_id] += 1;
                remake(pr; u0 = SA[1.0, 0.0, 0.0, Float64(ctx.sim_id), 0.0, 0.0])
            )
        )
        sol_once = solve(eprob_once, Boris(), CPU(); dt = 0.1, trajectories = 5)
        @test all(==(1), calls_small)
        @test length(sol_once.u) == 5

        calls_large = zeros(Int, 1200)
        eprob_large = EnsembleProblem(
            prob_guard;
            prob_func = (pr, ctx) -> (
                calls_large[ctx.sim_id] += 1;
                remake(pr; u0 = SA[1.0, 0.0, 0.0, 1.0, 0.0, 0.0])
            )
        )
        solve(
            eprob_large, Boris(), CPU();
            dt = 0.1, trajectories = 1200, raw_output = true, save_everystep = false
        )
        @test all(==(1), calls_large)

        # Empty batch and error paths
        raw_zero = solve(
            prob, Boris(), CPU();
            dt = 0.1, trajectories = 0, raw_output = true, save_everystep = false
        )
        @test size(raw_zero.u) == (0, 6, 2)
        @test isempty(raw_zero.terminated)
        xv_empty = zeros(0, 6)
        @test trace_boris!(xv_empty, xv_empty, param, dt, t0, nt) === xv_empty
        @test_throws DimensionMismatch trace_boris!(
            zeros(2, 5), zeros(2, 5), param, dt, t0, nt
        )
        @test_throws DimensionMismatch trace_boris!(zeros(3, 6), xv_in, param, dt, t0, nt)
    end

    @testset "ParticleProps, External Force, and Device Output" begin
        pp1 = ParticleProps(1.0, 2.0)
        @test isbitstype(typeof(pp1))
        @test pp1.q2m == 1.0 && pp1.m == 2.0 && pp1.weight == 1.0 && pp1.species_id == 0
        pp2 = ParticleProps(; q = 3.0, m = 6.0, weight = 0.5, species_id = 2)
        @test pp2.q2m == 0.5 && pp2.m == 6.0 && pp2.weight == 0.5 && pp2.species_id == 2
        pp_duck = ParticleProps((; q = -1.6, m = 3.2))
        @test pp_duck.q2m ≈ -0.5

        # Multi-species props in trace_boris! and EnsembleKernel
        p_ms = (; q2m = 1.0, m = 1.0, E = ZeroField(), B = constant_Bz)
        props = [ParticleProps(1.0, 1.0), ParticleProps(-2.0, 1.0)]
        xv_ms = [0.0 0.0 0.0 1.0 0.0 0.0; 0.0 0.0 0.0 1.0 0.0 0.0]
        xv_ms_out = similar(xv_ms)
        trace_boris!(xv_ms_out, xv_ms, p_ms, 0.05, 0.0, 20; props)
        r1, v1 = trace_boris(
            xv_ms[1, 1:3], xv_ms[1, 4:6], (; q2m = 1.0, E = ZeroField(), B = constant_Bz),
            0.05, 0.0, 20
        )
        r2, v2 = trace_boris(
            xv_ms[2, 1:3], xv_ms[2, 4:6], (; q2m = -2.0, E = ZeroField(), B = constant_Bz),
            0.05, 0.0, 20
        )
        @test xv_ms_out[1, :] ≈ vcat(r1, v1)
        @test xv_ms_out[2, :] ≈ vcat(r2, v2)
        @test_throws DimensionMismatch trace_boris!(
            xv_ms_out, xv_ms, p_ms, 0.05, 0.0, 20; props = props[1:1]
        )

        prob_ms = ODEProblem(dummy_f, SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p_ms)
        sol_ms = solve(prob_ms, Boris(), CPU(); dt = 0.05, trajectories = 2, props)
        @test sol_ms.u[1].u[end] ≈ vcat(r1, v1)
        @test sol_ms.u[2].u[end] ≈ vcat(r2, v2)
        @test sol_ms.u[1].prob.p.q2m == 1.0 && sol_ms.u[1].prob.p.m == 1.0
        @test sol_ms.u[2].prob.p.q2m == -2.0 && sol_ms.u[2].prob.p.m == 1.0
        @test_throws DimensionMismatch solve(
            prob_ms, Boris(), CPU(); dt = 0.05, trajectories = 1, props
        )

        # prob_func overriding q2m dynamically, and rejecting changed F
        eprob_q2m = EnsembleProblem(
            prob_ms;
            prob_func = (pr, ctx) -> remake(
                pr;
                p = (; q2m = ctx.sim_id == 1 ? 1.0 : -2.0, m = 1.0, E = ZeroField(), B = constant_Bz)
            )
        )
        sol_q2m = solve(eprob_q2m, Boris(), CPU(); dt = 0.05, trajectories = 2)
        @test sol_q2m.u[1].u[end] ≈ vcat(r1, v1)
        @test sol_q2m.u[2].u[end] ≈ vcat(r2, v2)
        @test sol_q2m.u[1].prob.p.q2m == 1.0 && sol_q2m.u[2].prob.p.q2m == -2.0

        eprob_bad_f = EnsembleProblem(
            prob_ms;
            prob_func = (pr, ctx) -> remake(
                pr;
                p = (; pr.p..., F = (r, t) -> SA[0.0, 0.0, 1.0])
            )
        )
        @test_throws ArgumentError solve(
            eprob_bad_f, Boris(), CPU(); dt = 0.05, trajectories = 2
        )

        # External force F across all Boris pushers, including neutral q2m = 0
        F_const(r, t) = SA[0.0, 0.0, 4.0]
        p_neutral = (; q2m = 0.0, m = 2.0, E = constant_Ey, B = constant_Bz, F = F_const)
        prob_n = ODEProblem(dummy_f, SA[0.0, 0.0, 0.0, 1.0, 2.0, 0.0], (0.0, 2.0), p_neutral)
        for alg_f in (Boris(), AdaptiveBoris(), MultistepBoris2(; n = 2), MultistepBoris4(; n = 2))
            sol_f = solve(prob_n, alg_f; dt = 0.05)
            # a_z = F_z / m = 2.0 => z(2) = 0.5 * 2 * 4 = 4.0, vz(2) = 4.0
            @test sol_f.u[end][1] ≈ 2.0 atol = 1.0e-12
            @test sol_f.u[end][2] ≈ 4.0 atol = 1.0e-12
            @test sol_f.u[end][3] ≈ 4.0 atol = 1.0e-11
            @test sol_f.u[end][6] ≈ 4.0 atol = 1.0e-12
        end
        p_rel_f = (;
            q2m = 1.0, m = 2.0, E = constant_Ey, B = constant_Bz, F = F_const, c = 100.0,
        )
        prob_rel_f = ODEProblem(
            dummy_f, SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p_rel_f
        )
        sol_b_rel = solve(prob_rel_f, Boris(); dt = 0.01)
        for alg_rel in (
                Vay(), AdaptiveVay(), HigueraCary(), AdaptiveHigueraCary(),
                MultistepBoris2(; n = 2),
            )
            sol_r_f = solve(prob_rel_f, alg_rel; dt = 0.01)
            @test sol_r_f.u[end] ≈ sol_b_rel.u[end] rtol = 1.0e-3
        end

        @test_throws ArgumentError solve(
            prob_ms, Boris(), CPU(); dt = 0.1, trajectories = 2, device_output = true
        )

        # With KA loaded, invalid backend reports Unsupported backend (not missing KA)
        let pf_calls = Ref(0), b_calls = Ref(0)
            p_cnt = (;
                q2m = 1.0,
                E = (r, t) -> (b_calls[] += 1; SA[0.0, 0.0, 0.0]),
                B = (r, t) -> (b_calls[] += 1; SA[0.0, 0.0, 1.0]),
            )
            eprob_cnt = EnsembleProblem(
                ODEProblem(
                    (u, p, t) -> u, SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p_cnt
                );
                prob_func = (pr, i, repeat) -> (pf_calls[] += 1; pr),
            )
            err_ek = try
                solve(eprob_cnt, Boris(), EnsembleKernel(:gpu); dt = 0.1, trajectories = 2)
                nothing
            catch e
                e
            end
            @test err_ek isa ArgumentError
            msg_ek = sprint(showerror, err_ek)
            @test occursin("Unsupported backend", msg_ek)
            @test !occursin("without KernelAbstractions.jl loaded", msg_ek)
            @test pf_calls[] == 0
            @test b_calls[] == 0

            xv_bad = [0.0 0.0 0.0 1.0 0.0 0.0]
            err_tb = try
                trace_boris!(similar(xv_bad), xv_bad, p_cnt, 0.1, 0.0, 2; backend = :gpu)
                nothing
            catch e
                e
            end
            @test err_tb isa ArgumentError
            msg_tb = sprint(showerror, err_tb)
            @test occursin("Unsupported backend", msg_tb)
            @test !occursin("without KernelAbstractions.jl loaded", msg_tb)
        end
    end
end

@testset "Ambiguities and WeightedEnsembleProblem" begin
    ext_ka = Base.get_extension(BorisPushers, :BorisPushersKernelAbstractionsExt)
    @test ext_ka !== nothing
    @test isempty(Test.detect_ambiguities(BorisPushers))
    @test isempty(Test.detect_ambiguities(ext_ka))

    param_w = (;
        q2m = 1.0,
        E = (x, t) -> SA[0.0, 1.0, 0.0],
        B = (x, t) -> SA[0.0, 0.0, 1.0],
    )
    prob_w = ODEProblem(
        (u, p, t) -> u, SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), param_w
    )
    eprob_w = EnsembleProblem(
        prob_w; output_func = (sol, i) -> (sol.u[end][1], false)
    )
    wprob = SciMLBase.WeightedEnsembleProblem(eprob_w, [0.4, 0.6])
    wsol = solve(wprob, Boris(), EnsembleKernel(:cpu); dt = 0.1, trajectories = 2)
    @test wsol isa SciMLBase.WeightedEnsembleSolution
    @test length(wsol.ensol.u) == 2
    @test wsol.weights == [0.4, 0.6]
end
