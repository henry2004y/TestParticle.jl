module test_perp_field

if !isdefined(Main, :test_common)
    Base.include(Main, joinpath(@__DIR__, "test_common.jl"))
end

using Test
using TestParticle
import TestParticle as TP
using TestParticle: PerpField, Field, ZeroField, ErasedField, LazyTimeInterpolator,
    FillExtrap, WrapExtrap, get_work_channels, full_to_gc
using BorisPushers
using OrdinaryDiffEqVerner: Vern7
using StaticArrays
using LinearAlgebra: norm, ⋅, ×, normalize
using InteractiveUtils: @code_typed
using KernelAbstractions: CPU
using JLArrays: JLBackend, JLArray

mutable struct CountingField{F}
    f::F
    count::Int
end
CountingField(f) = CountingField(f, 0)
function (c::CountingField)(x)
    c.count += 1
    return c.f(x)
end

mutable struct CountingTimeField{F}
    f::F
    count::Int
end
CountingTimeField(f) = CountingTimeField(f, 0)
function (c::CountingTimeField)(x, t)
    c.count += 1
    return c.f(x, t)
end

struct MockDevice end

@testset "PerpField" begin
    @testset "Projection math and edge cases" begin
        let
            B(x) = SA[1.0, 2.0, -2.0]
            E(x) = SA[3.0, -1.0, 4.0]
            ef = PerpField(E, B)
            x = SA[0.1, 0.2, 0.3]

            val = @inferred ef(x)
            @test val === @inferred ef(x, 0.5)
            @test val ⋅ B(x) ≈ 0.0 atol = 1.0e-14
            b̂ = normalize(B(x))
            @test val ≈ E(x) - (E(x) ⋅ b̂) * b̂

            # Float32 precision and inference
            B32(x) = SA[0.0f0, 3.0f0, 4.0f0]
            E32(x) = SA[1.0f0, 2.0f0, 5.0f0]
            ef32 = PerpField(E32, B32)
            x32 = SA[0.0f0, 0.0f0, 0.0f0]
            val32 = @inferred ef32(x32)
            @test val32 isa SVector{3, Float32}
            @test val32 ⋅ B32(x32) ≈ 0.0f0 atol = 1.0f-6

            # Magnetic null returns E unchanged without NaNs
            B_null(x) = SA[0.0, 0.0, 0.0]
            ef_null = PerpField(E, B_null)
            val_null = @inferred ef_null(x)
            @test val_null == E(x)
            @test !any(isnan, val_null)

            # NaN in B propagates NaNs
            B_nan(x) = SA[NaN, NaN, NaN]
            ef_nan = PerpField(E, B_nan)
            @test all(isnan, ef_nan(x))

            # ZeroField / nothing handling
            @test PerpField(nothing, B)(x) == SA[0.0, 0.0, 0.0]
            @test PerpField(E, nothing)(x) == E(x)
            @test PerpField(nothing, nothing)(x) == SA[0.0, 0.0, 0.0]

            # Array inputs rejected
            arr = zeros(3, 2, 2, 2)
            @test_throws ArgumentError PerpField(arr, B)
            @test_throws ArgumentError PerpField(E, arr)

            # show formatting
            str = sprint(show, ef)
            @test occursin("PerpField", str)
            @test occursin("Time-dependent: false", str)
        end
    end

    @testset "Time-dependence and calling conventions" begin
        let
            B_static(x) = SA[0.0, 0.0, 1.0 + x[1]]
            E_static(x) = SA[1.0, 0.0, 2.0]
            B_time(x, t) = SA[0.0, sin(t), cos(t)]
            E_time(x, t) = SA[1.0, cos(t), sin(t) + 0.5]
            x = SA[0.2, 0.3, 0.4]
            t = 0.7

            ef_ss = PerpField(E_static, B_static)
            @test !TP.is_time_dependent(ef_ss)
            @test ef_ss(x) == ef_ss(x, t)

            for (E_in, B_in) in (
                    (E_time, B_static), (E_static, B_time), (E_time, B_time),
                )
                ef = PerpField(E_in, B_in)
                @test TP.is_time_dependent(ef)
                @test_throws ArgumentError ef(x)
                E_val = TP.is_time_dependent(E_in) ? E_in(x, t) : E_in(x)
                B_val = TP.is_time_dependent(B_in) ? B_in(x, t) : B_in(x)
                res = @inferred ef(x, t)
                @test res ⋅ B_val ≈ 0.0 atol = 1.0e-14
                @test res ≈ E_val - ((E_val ⋅ B_val) / (B_val ⋅ B_val)) * B_val
            end
        end
    end

    @testset "Autodiff and derivatives" begin
        let
            B_s(x) = SA[0.2 * x[2], 0.3 * x[1], 1.0 + 0.1 * x[3]]
            E_s(x) = SA[1.0 + x[1], -0.5 * x[2], 0.4 * x[3]]
            ef_s = PerpField(E_s, B_s)
            pos = SA[0.3, -0.4, 0.5]

            @test TP.jacobian(ef_s, pos, 0.2) ≈
                TP.ForwardDiff.jacobian(r -> ef_s(r, 0.2), pos)
            @test TP.derivative_t(ef_s, pos, 0.2) == zero(pos)

            # Time-dependent
            B_t(x, t) = SA[0.1 * x[2], 0.2 * sin(t), 1.0 + 0.1 * x[1]]
            E_t(x, t) = SA[1.0 + 0.2 * t, 0.3 * x[1], 0.5 * cos(t)]
            ef_t = PerpField(E_t, B_t)
            @test TP.jacobian(ef_t, pos, 0.4) ≈
                TP.ForwardDiff.jacobian(r -> ef_t(r, 0.4), pos)
            @test TP.derivative_t(ef_t, pos, 0.4) ≈
                TP.ForwardDiff.derivative(τ -> ef_t(pos, τ), 0.4)

            # LazyTimeInterpolator
            times = [0.0, 1.0, 2.0]
            loader_E(i) = r -> SA[r[1] + times[i], r[2], 0.5 + times[i]]
            loader_B(i) = r -> SA[0.2 * r[2], 0.1 * times[i], 1.0 + 0.1 * r[3]]
            ef_lazy = PerpField(
                LazyTimeInterpolator(times, loader_E),
                LazyTimeInterpolator(times, loader_B)
            )
            @test TP.jacobian(ef_lazy, pos, 0.5) ≈
                TP.ForwardDiff.jacobian(r -> ef_lazy(r, 0.5), pos)
            @test TP.derivative_t(ef_lazy, pos, 0.5) ≈
                TP.ForwardDiff.derivative(τ -> ef_lazy(pos, τ), 0.5)

            # Magnetic null AD must not produce NaNs
            B_xline(x) = SA[x[1], x[2], 0.0]
            E_rec(x) = SA[0.0, 0.0, 1.0]
            ef_xline = PerpField(E_rec, B_xline)
            J_null = TP.jacobian(ef_xline, SA[0.0, 0.0, 0.0], 0.0)
            @test !any(isnan, J_null)
            @test J_null == zeros(3, 3)
        end
    end

    @testset "prepare, ErasedField, and Adapt" begin
        let
            B(x) = SA[0.0, 0.2, 1.0]
            E(x) = SA[1.0, 0.0, 0.5]
            ef = PerpField(E, B)

            p = prepare(; E = ef, B, species = Proton)
            @test p.E === ef
            @test p.E.B === p.B

            p_erased = prepare(; E = ef, B, species = Proton, erased = true)
            @test p_erased.E isa ErasedField{false}
            x = SA[0.1, 0.2, 0.3]
            @test p_erased.E(x, 0.0) ≈ ef(x, 0.0)

            adapted = TP.Adapt.adapt(MockDevice(), p_erased.E)
            @test adapted.field_function isa PerpField{false}
            @test adapted(x, 0.0) ≈ ef(x, 0.0)
        end
    end

    @testset "Single-B evaluation fast path" begin
        let
            B_base(x) = SA[0.1 * x[2], -0.1 * x[1], 1.0e-2]
            E_base(x) = SA[1.0e-3, -0.5e-3, 0.8e-3]
            cE = CountingField(E_base)
            cB = CountingField(B_base)
            ef = PerpField(cE, cB)
            p = prepare(; E = ef, B = cB, q = 1.0, m = 1.0, c = 1.0)

            u0 = SA[0.0, 0.0, 0.0, 0.2, 0.0, 0.1]
            tspan = (0.0, 1.0)
            dt = 0.05

            # Vern7 (FullOrbit)
            cE.count = 0; cB.count = 0
            sol_vern = solve(TraceProblem(u0, tspan, p), Vern7())
            @test cE.count > 0
            @test cB.count == cE.count

            # Boris
            cE.count = 0; cB.count = 0
            sol_boris = solve(TraceProblem(u0, tspan, p), Boris(); dt)
            @test cE.count > 0
            @test cB.count == cE.count

            # MultistepBoris2
            cE.count = 0; cB.count = 0
            solve(TraceProblem(u0, tspan, p), MultistepBoris2(; n = 2); dt)
            @test cE.count > 0
            @test cB.count == cE.count

            # HigueraCary (RelativisticOrbit)
            cE.count = 0; cB.count = 0
            prob_rel = TraceProblem{RelativisticOrbit}(u0, tspan, p)
            solve(prob_rel, HigueraCary(); dt)
            @test cE.count > 0
            @test cB.count == cE.count

            # GuidingCenter (explicit dt avoids the extra B call in _gc_initial_dt)
            u0_gc = SA[0.0, 0.0, 0.0, 0.1, 0.02]
            cE.count = 0; cB.count = 0
            solve(TraceGCProblem(u0_gc, tspan, p), Vern7(); dt)
            @test cE.count > 0
            @test cB.count == cE.count

            # Diagnostics: get_fields and get_work_rates
            cE.count = 0; cB.count = 0
            Es, Bs = get_fields(sol_boris)
            @test cE.count == length(sol_boris.t)
            @test cB.count == cE.count
            @test all(i -> abs(Es[i] ⋅ Bs[i]) < 1.0e-15, eachindex(Es))

            cE.count = 0; cB.count = 0
            wr = get_work_rates(sol_boris)
            @test cE.count == length(sol_boris.t)
            @test cB.count == cE.count
            @test all(w -> abs(w[1]) < 1.0e-15, wr)

            # AdaptiveHybrid (+1 B evaluation at t0 for initial adiabaticity Jacobian)
            cE.count = 0; cB.count = 0
            solve(
                TraceProblem(u0, tspan, p), AdaptiveHybrid(; threshold = 0.0, dtmax = 0.2)
            )
            @test cE.count > 0
            @test cB.count == cE.count + 1

            # Time-dependent CountingTimeField
            cE_t = CountingTimeField((x, t) -> E_base(x) * (1 + 0.1 * t))
            cB_t = CountingTimeField((x, t) -> B_base(x))
            p_t = prepare(; E = PerpField(cE_t, cB_t), B = cB_t, q = 1.0, m = 1.0)
            cE_t.count = 0; cB_t.count = 0
            solve(TraceProblem(u0, tspan, p_t), Boris(); dt)
            @test cE_t.count > 0
            @test cB_t.count == cE_t.count

            # Fallback when PerpField wraps a distinct B2 !== p.B
            B2(x) = SA[0.0, 1.0, 0.0]
            ef_diff = PerpField(E_base, B2)
            p_diff = prepare(; E = ef_diff, B = B_base, q = 1.0, m = 1.0)
            dv = TP.get_dv(SA[0.0, 0.0, 0.0], SA[0.0, 0.0, 0.0], p_diff, 0.0)
            @test dv ≈ SA[1.0e-3, 0.0, 0.8e-3]
        end
    end

    @testset "GPU adaptation and kernel tracing" begin
        let
            nx = ny = nz = 6
            gx = range(0.0, 5.0; length = nx)
            gy = range(0.0, 5.0; length = ny)
            gz = range(0.0, 5.0; length = nz)
            B_arr = zeros(3, nx, ny, nz)
            E_arr = zeros(3, nx, ny, nz)
            for k in 1:nz, j in 1:ny, i in 1:nx
                θ = 0.3 * gx[i] + 0.2 * gy[j]
                B_arr[:, i, j, k] = SA[sin(θ), cos(θ), 1.0]
                V_loc = SA[0.1 * gy[j], -0.1 * gx[i], 0.05 * gz[k]]
                E_arr[:, i, j, k] = -(V_loc × B_arr[:, i, j, k])
            end
            B_itp = build_interpolator(B_arr, (gx, gy, gz); bc = WrapExtrap())
            E_itp = build_interpolator(E_arr, (gx, gy, gz); bc = WrapExtrap())
            ef = PerpField(E_itp, B_itp)
            p = prepare(; E = ef, B = B_itp, q = 1.0, m = 1.0)

            ef_cpu = BorisPushers.adapt_field_to_gpu(ef, CPU())
            @test ef_cpu === ef

            ef_jl = BorisPushers.adapt_field_to_gpu(ef, JLBackend())
            @test ef_jl isa PerpField{false}
            @test ef_jl.E.field_function isa TP.GPUGrid
            @test ef_jl.B.field_function isa TP.GPUGrid

            p_jl = BorisPushers.adapt_params(p, JLBackend())
            @test p_jl.E isa PerpField{false}
            @test p_jl.E.B.B === p_jl.B

            p_diff_jl = BorisPushers.adapt_params(
                prepare(; E = PerpField(E_itp, deepcopy(B_itp)), B = B_itp, q = 1.0, m = 1.0),
                JLBackend()
            )
            pt_test = SA[1.5, 2.0, 2.5]
            m_same = which(
                BorisPushers.eval_fields,
                (typeof(p_jl.E), typeof(p_jl.B), typeof(pt_test), Float64)
            )
            m_diff = which(
                BorisPushers.eval_fields,
                (typeof(p_diff_jl.E), typeof(p_diff_jl.B), typeof(pt_test), Float64)
            )
            @test m_same !== m_diff
            ci_same, _ = @code_typed optimize = true BorisPushers.eval_fields(
                p_jl.E, p_jl.B, pt_test, 0.0
            )
            ci_diff, _ = @code_typed optimize = true BorisPushers.eval_fields(
                p_diff_jl.E, p_diff_jl.B, pt_test, 0.0
            )
            @test length(ci_same.code) < length(ci_diff.code)
            @test TP.Adapt.adapt(MockDevice(), p_jl.E).B.B === p_jl.B

            pts = [SA[1.5, 2.0, 2.5], SA[2.3, 1.4, 3.7], SA[4.1, 0.8, 1.2]]
            pts_jl = JLArray(pts)
            @test Array(p_jl.E.(pts_jl, 0.0)) ≈ ef.(pts, 0.0)
            @test Array(p_jl.B.(pts_jl, 0.0)) ≈ B_itp.(pts, 0.0)
            eval_jl = Array(
                BorisPushers.eval_fields.(Ref(p_jl.E), Ref(p_jl.B), pts_jl, 0.0)
            )
            @test first.(eval_jl) ≈ ef.(pts, 0.0)
            @test last.(eval_jl) ≈ B_itp.(pts, 0.0)

            prob = TraceProblem(
                SA[1.5, 2.0, 2.5, 0.3, -0.2, 0.4], (0.0, 1.0), p;
                prob_func = (prob, ctx) -> remake(
                    prob; u0 = prob.u0 + SA[0.1 * ctx.sim_id, 0.0, 0.0, 0.0, 0.0, 0.0]
                )
            )
            sol_ens = solve(
                prob, Boris(), EnsembleSerial(); dt = 0.05, trajectories = 2
            )
            sol_cpu = solve(prob, Boris(), CPU(); dt = 0.05, trajectories = 2)
            for idx in 1:2
                @test sol_cpu.u[idx].u ≈ sol_ens.u[idx].u rtol = 1.0e-12
            end
            if isdefined(Main, :CUDA) && Main.CUDA.functional()
                sol_cuda = solve(
                    prob, Boris(), Main.CUDA.CUDABackend(); dt = 0.05, trajectories = 2
                )
                for idx in 1:2
                    @test sol_cuda.u[idx].u ≈ sol_cpu.u[idx].u rtol = 1.0e-12
                end
            end
        end
    end

    @testset "Curved ideal-MHD spurious E_parallel mitigation" begin
        let
            nx = ny = nz = 9
            gx = range(0.0, 4.0; length = nx)
            gy = range(0.0, 4.0; length = ny)
            gz = range(0.0, 4.0; length = nz)
            B_arr = zeros(3, nx, ny, nz)
            V_arr = zeros(3, nx, ny, nz)
            E_arr = zeros(3, nx, ny, nz)

            for k in 1:nz, j in 1:ny, i in 1:nx
                θ = 0.6 * gx[i] + 0.4 * gy[j]
                Bvec = SA[sin(θ), cos(θ), 0.7]
                Vvec = SA[0.15 * cos(0.5 * gy[j]), 0.15 * sin(0.5 * gz[k]), 0.1 * gx[i]]
                B_arr[:, i, j, k] = Bvec
                V_arr[:, i, j, k] = Vvec
                E_arr[:, i, j, k] = -(Vvec × Bvec)
            end

            # Nodes satisfy E ⋅ B == 0 identically.
            @test all(
                abs(E_arr[:, i, j, k] ⋅ B_arr[:, i, j, k]) < 1.0e-14 for
                    i in 1:nx, j in 1:ny, k in 1:nz
            )

            B_itp = build_interpolator(B_arr, (gx, gy, gz); bc = WrapExtrap())
            V_itp = build_interpolator(V_arr, (gx, gy, gz); bc = WrapExtrap())
            E_itp = build_interpolator(E_arr, (gx, gy, gz); bc = WrapExtrap())

            E_vxb = x -> -(V_itp(x) × B_itp(x))
            E_perp = PerpField(E_itp, B_itp)

            # Interior point shows spurious E_par from independent (E, B) interpolation
            pt = SA[1.25, 1.75, 2.25]
            B_pt = B_itp(pt)
            Epar_indep = abs(E_itp(pt) ⋅ normalize(B_pt))
            Epar_vxb = abs(E_vxb(pt) ⋅ normalize(B_pt))
            Epar_perp = abs(E_perp(pt) ⋅ normalize(B_pt))
            @test Epar_indep > 1.0e-3
            @test Epar_vxb < 1.0e-14
            @test Epar_perp < 1.0e-14

            # Full-orbit Boris: compare cumulative spurious parallel work W_par
            p_indep = prepare(; E = E_itp, B = B_itp, q = 1.0, m = 1.0)
            p_perp = prepare(; E = E_perp, B = B_itp, q = 1.0, m = 1.0)
            p_vxb = prepare(; E = E_vxb, B = B_itp, q = 1.0, m = 1.0)

            u0 = SA[1.25, 1.75, 2.25, 0.2, -0.1, 0.5]
            tspan = (0.0, 4.0)
            dt = 0.05

            sol_indep = solve(TraceProblem(u0, tspan, p_indep), Boris(); dt)
            sol_perp = solve(TraceProblem(u0, tspan, p_perp), Boris(); dt)
            sol_vxb = solve(TraceProblem(u0, tspan, p_vxb), Boris(); dt)

            max_Ppar(sol) = maximum(
                abs(get_work_channels(u, sol.prob.p, t)[1]) for (u, t) in zip(sol.u, sol.t)
            )
            @test max_Ppar(sol_indep) > 1.0e-3
            @test max_Ppar(sol_perp) < 1.0e-14
            @test max_Ppar(sol_vxb) < 1.0e-14

            # Guiding-center tracing: PerpField eliminates spurious P_par
            u0_gc = full_to_gc(u0, p_perp; t = 0.0)
            sol_gc_indep = solve(TraceGCProblem(u0_gc, tspan, p_indep), Vern7())
            sol_gc_perp = solve(TraceGCProblem(u0_gc, tspan, p_perp), Vern7())

            max_Ppar_gc(sol) = maximum(
                abs(get_work_channels(u, sol.prob.p, t; model = GuidingCenter())[1]) for
                    (u, t) in zip(sol.u, sol.t)
            )
            @test max_Ppar_gc(sol_gc_indep) > 1.0e-3
            @test max_Ppar_gc(sol_gc_perp) < 1.0e-14
        end
    end
end

end # module test_perp_field
