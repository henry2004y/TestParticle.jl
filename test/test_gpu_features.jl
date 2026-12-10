module test_gpu_features

if !isdefined(Main, :test_common)
    Base.include(Main, joinpath(@__DIR__, "test_common.jl"))
end

using Test
using TestParticle
import TestParticle as TP
using BorisPushers
using StaticArrays
using KernelAbstractions
using JLArrays
using LinearAlgebra: norm
import TestParticle.ForwardDiff
using OrdinaryDiffEqLowOrderRK, OrdinaryDiffEqVerner
using ..test_common: uniform_B, zero_E, max_rel_diff

@testset "Phase 2 GPU-first and isbits features" begin
    @testset "isbits invariants" begin
        @test isbitstype(typeof(ParticleProps(1.0, 1.0)))
        @test isbitstype(typeof(TP.AdaptiveHybrid(; dtmax = 1.0)))
        @test isbitstype(typeof(TP.AdaptiveHybrid(; dtmax = 1.0, adiabaticity = :jacobian)))
        @test isbitstype(typeof(TP.OpenBoundary()))
        @test isbitstype(typeof(TP.PeriodicBox((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))))
        @test isbitstype(typeof(TP.ReflectingBox((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))))
        @test isbitstype(typeof(TP.AbsorbingBox((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))))
        @test isbitstype(typeof(TP.AbsorbingSphere(2.0)))
        @test isbitstype(typeof(TP.PlaneDetector(SA[0.0, 0.0, 0.0], SA[1.0, 0.0, 0.0])))
        @test isbitstype(typeof(TP.DiskDetector(SA[0.0, 0.0, 0.0], SA[1.0, 0.0, 0.0], 1.0)))
        @test isbitstype(typeof(TP.SphereDetector(SA[0.0, 0.0, 0.0], 1.0)))

        @test TP.AdaptiveHybrid(; dtmax = 1.0).adiabaticity === TP.CurvatureAdiabaticity()
        @test TP.AdaptiveHybrid(;
            dtmax = 1.0, adiabaticity = TP.GradBAdiabaticity()
        ).adiabaticity === TP.GradBAdiabaticity()
        @test_throws ArgumentError TP.AdaptiveHybrid(; dtmax = 1.0, adiabaticity = "bogus")
    end

    @testset "Analytical trilinear GPUGrid value_and_jacobian" begin
        x = 0.0:1.0:4.0
        y = 0.0:1.0:4.0
        z = 0.0:1.0:4.0
        B_arr = [SA[2xi + yj, 3yj - zk, 4zk + 0.5xi] for xi in x, yj in y, zk in z]
        for bc in (TP.ClampExtrap(), TP.WrapExtrap(), TP.FillExtrap(NaN))
            fi = build_interpolator(B_arr, x, y, z, 1, bc)
            g = TP._to_gpu_grid(fi, CPU())
            pt = SA[1.3, 2.7, 3.2]
            val, J = TP.value_and_jacobian(g, pt)
            @test val ≈ g(pt) rtol = 1.0e-12
            @test J ≈ ForwardDiff.jacobian(g, pt) rtol = 1.0e-12
            if bc isa TP.ClampExtrap
                v_out, J_out = TP.value_and_jacobian(g, SA[5.2, 2.0, 2.0])
                @test v_out ≈ g(SA[5.2, 2.0, 2.0])
                @test all(iszero, J_out[:, 1])
            elseif bc isa TP.FillExtrap
                v_out, J_out = TP.value_and_jacobian(g, SA[5.2, 2.0, 2.0])
                @test all(isnan, v_out)
                @test iszero(J_out)
            end
        end

        # Non-uniform grid Jacobian vs ForwardDiff
        x_nu = [0.0, 0.5, 1.5, 3.0, 4.0]
        y_nu = [0.0, 1.0, 2.5, 4.0]
        z_nu = collect(0.0:1.0:3.0)
        B_nu = [SA[xi * yj, yj + zk, xi - zk] for xi in x_nu, yj in y_nu, zk in z_nu]
        fi_nu = build_interpolator(TP.RectilinearGrid, B_nu, x_nu, y_nu, z_nu)
        g_nu = TP._to_gpu_grid(fi_nu, CPU())
        pt_nu = SA[0.9, 1.8, 2.4]
        val_nu, J_nu = TP.value_and_jacobian(g_nu, pt_nu)
        @test val_nu ≈ g_nu(pt_nu) rtol = 1.0e-12
        @test J_nu ≈ ForwardDiff.jacobian(g_nu, pt_nu) rtol = 1.0e-12

        # Codegen check: unrolled, zero loop or dynamic getfield on uniform GPUGrid
        fi_u = build_interpolator(B_arr, x, y, z, 1, TP.FillExtrap(NaN))
        g_u = TP._to_gpu_grid(fi_u, CPU())
        let (ci, rt) = only(
                Base.code_typed(TP.value_and_jacobian, Tuple{typeof(g_u), SVector{3, Float64}})
            )
            @test rt <: Tuple{SVector{3, Float64}, SMatrix{3, 3, Float64, 9}}
            @test !any(enumerate(ci.code)) do (i, s)
                (s isa Core.GotoNode && s.label <= i) ||
                    (s isa Core.GotoIfNot && s.dest <= i)
            end
            @test !any(ci.code) do s
                s isa Expr && s.head === :call && length(s.args) >= 3 &&
                    s.args[1] isa GlobalRef && s.args[1].name === :getfield &&
                    !(s.args[3] isa Union{Int, Symbol, QuoteNode})
            end
        end
    end

    @testset "GPUGridSlab time-dependent fields and GPU tracing" begin
        x = -2.0:1.0:2.0
        y = -2.0:1.0:2.0
        z = -2.0:1.0:2.0
        B1_arr = [SA[0.0, 0.0, 1.0e-8] for _ in x, _ in y, _ in z]
        B2_arr = [SA[0.0, 0.0, 2.0e-8] for _ in x, _ in y, _ in z]
        fi1 = build_interpolator(B1_arr, x, y, z, 1, TP.ClampExtrap())
        fi2 = build_interpolator(B2_arr, x, y, z, 1, TP.ClampExtrap())
        slab_cpu = TP.GPUGridSlab(fi1, fi2, 0.0, 1.0, CPU())
        @test isbitstype(typeof(slab_cpu.g1.axes)) && isbitstype(typeof(slab_cpu.inv_dt))
        @test slab_cpu(SA[0.0, 0.0, 0.0], 0.25) ≈ SA[0.0, 0.0, 1.25e-8]
        @test slab_cpu(SA[0.0, 0.0, 0.0], -1.0) ≈ SA[0.0, 0.0, 1.0e-8]
        @test slab_cpu(SA[0.0, 0.0, 0.0], 2.0) ≈ SA[0.0, 0.0, 2.0e-8]
        @test_throws ArgumentError slab_cpu(SA[0.0, 0.0, 0.0])
        @test_throws ArgumentError TP.GPUGridSlab(fi1, fi2, 1.0, 0.5, CPU())

        B_analytic(r, t) = SA[0.0, 0.0, (1.0 + clamp(t, 0.0, 1.0)) * 1.0e-8]
        p_ana = prepare(; B = B_analytic, species = Proton)
        p_slab = prepare(; B = slab_cpu, species = Proton)
        u0 = [0.0, 0.0, 0.0, 1.0e4, 0.0, 0.0]
        tspan = (0.0, 1.0)
        dt = 0.01

        sol_ana = solve(
            TraceProblem(u0, tspan, p_ana), Boris(), CPU();
            dt, trajectories = 2, raw_output = true, save_everystep = false
        )
        sol_slab_cpu = solve(
            TraceProblem(u0, tspan, p_slab), Boris(), CPU();
            dt, trajectories = 2, raw_output = true, save_everystep = false
        )
        @test sol_slab_cpu.u ≈ sol_ana.u rtol = 1.0e-12

        jl_u0 = JLArray(Float64[0.0 0.0 0.0 1.0e4 0.0 0.0; 0.0 0.0 0.0 1.0e4 0.0 0.0])
        sol_slab_jl = solve(
            TraceProblem(u0, tspan, p_slab), Boris(), JLBackend();
            dt, trajectories = 2, u0 = jl_u0, raw_output = true, device_output = true,
            save_everystep = false
        )
        @test sol_slab_jl.u isa JLArray
        @test Array(sol_slab_jl.u) ≈ sol_slab_cpu.u rtol = 1.0e-12
    end

    @testset "Device-resident EnsembleKernel (u0, device_output, props, F)" begin
        F_grav(r, t) = SA[0.0, 0.0, 1.0e-25]
        param = prepare(; E = zero_E, B = uniform_B, F = F_grav, species = Proton)
        u0_mat = Float64[
            0.0 0.0 0.0 1.0e4 0.0 0.0
            0.1 0.0 0.0 2.0e4 0.0 0.0
            0.2 0.0 0.0 3.0e4 0.0 0.0
        ]
        props = [
            ParticleProps(Proton),
            ParticleProps(Electron),
            ParticleProps(0.5 * Proton.q / Proton.m, 2.0 * Proton.m),
        ]
        prob = TraceProblem(u0_mat[1, :], (0.0, 1.0e-6), param)
        jl_u0 = JLArray(u0_mat)
        jl_props = JLArray(props)
        boundary = TP.AbsorbingSphere(0.35)

        for (saveat, save_start, save_end, save_everystep) in (
                ((), false, true, false),
                ((), true, true, false),
                (1.0e-7, true, true, false),
                ((), true, true, true),
            )
            res_cpu = solve(
                prob, Boris(), CPU();
                dt = 1.0e-8, trajectories = 3, u0 = u0_mat, props,
                saveat, save_start, save_end, save_everystep,
                raw_output = true, isoutside = boundary
            )
            res_jl = solve(
                prob, Boris(), JLBackend();
                dt = 1.0e-8, trajectories = 3, u0 = jl_u0, props = jl_props,
                saveat, save_start, save_end, save_everystep,
                raw_output = true, device_output = true, isoutside = boundary
            )
            @test res_jl.u isa JLArray
            @test res_jl.terminated isa JLArray
            @test res_jl.t ≈ res_cpu.t
            @test Array(res_jl.u) ≈ res_cpu.u rtol = 1.0e-12
            @test Array(res_jl.terminated) == res_cpu.terminated
        end
    end

    @testset "Guiding-center GPU kernel (trace_gc_kernel!)" begin
        x = -5.0:1.0:5.0
        y = -5.0:1.0:5.0
        z = -5.0:1.0:5.0
        B_func(r) = SA[-1.0e-9 * r[1] * r[3], -1.0e-9 * r[2] * r[3], 1.0e-6 + 1.0e-9 * r[3]^2]
        E_func(r) = SA[1.0e-4, 0.0, 0.0]
        B_grid = [B_func(SA[xi, yj, zk]) for xi in x, yj in y, zk in z]
        E_grid = [E_func(SA[xi, yj, zk]) for xi in x, yj in y, zk in z]
        p_gc = prepare(;
            E = build_interpolator(E_grid, x, y, z, 1, TP.ClampExtrap()),
            B = build_interpolator(B_grid, x, y, z, 1, TP.ClampExtrap()),
            species = Proton
        )
        y0_mat = Float64[
            0.2 0.1 0.0 1.0e4 1.0e-15
            -0.2 0.2 0.3 -5.0e3 2.0e-15
        ]
        dt = 1.0e-5
        nt = 20
        tspan = (0.0, nt * dt)

        y_cpu = similar(y0_mat)
        TP.trace_gc_kernel!(y_cpu, y0_mat, p_gc, dt, 0.0, nt, GuidingCenter(); backend = CPU())
        y_jl = JLArray(y0_mat)
        TP.trace_gc_kernel!(y_jl, y_jl, p_gc, dt, 0.0, nt, GuidingCenter())
        @test Array(y_jl) ≈ y_cpu rtol = 1.0e-12

        # Compare against fixed-step RK4 reference (same step over C^0 trilinear cell boundaries)
        for i in 1:2
            sol_rk4 = solve(
                TraceGCProblem(SVector{5}(y0_mat[i, :]), tspan, p_gc), RK4();
                dt, adaptive = false
            )
            @test y_cpu[i, :] ≈ collect(sol_rk4.u[end]) rtol = 1.0e-11
        end

        # Compare against adaptive Vern7 on a smooth analytical field
        p_gc_smooth = prepare(; E = E_func, B = B_func, species = Proton)
        y_smooth_cpu = similar(y0_mat)
        TP.trace_gc_kernel!(
            y_smooth_cpu, y0_mat, p_gc_smooth, dt, 0.0, nt, GuidingCenter(); backend = CPU()
        )
        for i in 1:2
            sol_ref = solve(
                TraceGCProblem(SVector{5}(y0_mat[i, :]), tspan, p_gc_smooth), Vern7();
                reltol = 1.0e-10, abstol = 1.0e-10
            )
            @test y_smooth_cpu[i, :] ≈ collect(sol_ref.u[end]) rtol = 1.0e-7
        end

        # Relativistic guiding center + AbsorbingSphere check
        u0_rel_gc = Float64[0.0 0.0 0.0 0.4 * TP.c 1.0e-15]
        p_rel_gc = (; p_gc..., c = TP.c)
        y_rel_cpu = similar(u0_rel_gc)
        st_cpu = zeros(Int32, 1)
        sph = TP.AbsorbingSphere(0.1)
        TP.trace_gc_kernel!(
            y_rel_cpu, u0_rel_gc, p_rel_gc, 1.0e-9, 0.0, 50, RelativisticGuidingCenter();
            isoutside = sph, status = st_cpu, backend = CPU()
        )
        y_rel_jl = JLArray(u0_rel_gc)
        st_jl = JLArray(zeros(Int32, 1))
        TP.trace_gc_kernel!(
            y_rel_jl, y_rel_jl, p_rel_gc, 1.0e-9, 0.0, 50, RelativisticGuidingCenter();
            isoutside = sph, status = st_jl
        )
        @test Array(st_jl) == st_cpu
        @test st_cpu[1] > 0
        @test Array(y_rel_jl) ≈ y_rel_cpu rtol = 1.0e-12
    end

    @testset "isbits Boundaries and Subcycled Boris" begin
        pb = TP.PeriodicBox((-1.0f0, -1.0f0, -1.0f0), (1.0f0, 1.0f0, 1.0f0))
        r_w, v_w, abs_w = TP.apply_boundary(SA[2.25f0, -1.5f0, 1.0f0], SA[1.0f0, 2.0f0, 3.0f0], pb)
        @test r_w ≈ SA[0.25f0, 0.5f0, -1.0f0]
        @test v_w === SA[1.0f0, 2.0f0, 3.0f0]
        @test !abs_w
        @test eltype(r_w) === Float32

        rb = TP.ReflectingBox((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
        r_r, v_r, abs_r = TP.apply_boundary(SA[1.2, -0.3, 2.3], SA[4.0, -5.0, 6.0], rb)
        @test r_r ≈ SA[0.8, 0.3, 0.3]
        @test v_r ≈ SA[-4.0, 5.0, 6.0] # +z crossed twice => same sign
        @test !abs_r

        ab = TP.AbsorbingBox((-1.0, -1.0, -1.0), (1.0, 1.0, 1.0))
        as = TP.AbsorbingSphere(SA[0.0, 0.0, 0.0], 1.5)
        @test ab(SA[1.1, 0.0, 0.0, 0.0, 0.0, 0.0], nothing, 0.0)
        @test !as(SA[1.0, 0.0, 0.0, 0.0, 0.0, 0.0], nothing, 0.0)
        @test as(SA[2.0, 0.0, 0.0, 0.0, 0.0, 0.0], nothing, 0.0)

        # Subcycled Boris vs Vern7 reference in gradient-B field (ρ ≈ 1 m, macro dt = T_g0)
        B_grad(r, t) = SA[0.0, 0.0, 1.0e-4 * (1.0 + 0.2 * r[1])]
        p_sub = prepare(; E = zero_E, B = B_grad, species = Proton)
        xv_sub0 = Float64[0.5 0.0 0.0 1.0e4 0.0 0.0]
        dt_macro = TP.get_gyroperiod(1.0e-4)
        nt_macro = 5
        xv_sub_cpu = similar(xv_sub0)
        TP.trace_boris_subcycled!(
            xv_sub_cpu, xv_sub0, p_sub, dt_macro, 0.0, nt_macro, Boris();
            safety = 0.002, k_max = 1024, boundary = TP.OpenBoundary(), backend = CPU()
        )
        xv_sub_jl = similar(JLArray(xv_sub0))
        TP.trace_boris_subcycled!(
            xv_sub_jl, JLArray(xv_sub0), p_sub, dt_macro, 0.0, nt_macro, Boris();
            safety = 0.002, k_max = 1024, boundary = TP.OpenBoundary()
        )
        @test Array(xv_sub_jl) ≈ xv_sub_cpu rtol = 1.0e-12
        sol_ref = solve(
            TraceProblem(xv_sub0[1, :], (0.0, nt_macro * dt_macro), p_sub), Vern7();
            reltol = 1.0e-9, abstol = 1.0e-9
        )
        @test xv_sub_cpu[1, :] ≈ collect(sol_ref.u[end]) rtol = 1.0e-3

        # Subcycled Boris with reflecting boundary
        p_free = prepare(; E = zero_E, B = zero_E, species = Proton)
        xv_b0 = Float64[0.5 0.5 0.5 1.0 0.0 0.0]
        xv_b_out = similar(xv_b0)
        TP.trace_boris_subcycled!(
            xv_b_out, xv_b0, p_free, 0.3, 0.0, 3, Boris();
            boundary = rb, backend = CPU()
        )
        @test xv_b_out[1, 1] ≈ 0.6 atol = 1.0e-12
        @test xv_b_out[1, 4] ≈ -1.0 atol = 1.0e-12
    end

    @testset "Batch trace_first_crossing! and Device Histograms" begin
        p = prepare(; E = zero_E, B = uniform_B, q = 0.0, m = 1.0)
        det = TP.PlaneDetector(SA[1.0, 0.0, 0.0], SA[1.0, 0.0, 0.0])
        xv_in = Float64[
            0.0 0.0 0.0 2.0 0.0 0.0
            0.0 0.5 0.0 1.0 0.0 0.0
            0.0 0.0 0.0 -1.0 0.0 0.0
        ]
        out_cpu = similar(xv_in)
        TP.trace_first_crossing!(out_cpu, xv_in, p, (0.0, 2.0), 0.1, det, Boris(); backend = CPU())
        out_jl = JLArray(zeros(size(xv_in)))
        TP.trace_first_crossing!(out_jl, JLArray(xv_in), p, (0.0, 2.0), 0.1, det, Boris())
        out_jl_h = Array(out_jl)
        @test out_cpu[1, 1] ≈ 1.0
        @test out_cpu[2, 1] ≈ 1.0 && out_cpu[2, 2] ≈ 0.5
        @test all(isnan, out_cpu[3, :])
        @test out_jl_h[1:2, :] ≈ out_cpu[1:2, :]
        @test all(isnan, out_jl_h[3, :])

        # EnergyHistogram (linear and log10) + VDFHistogram on CPU and JLBackend
        xv_h = Float64[
            0.0 0.0 0.0 1.0 0.0 0.0
            0.0 0.0 0.0 2.0 0.0 0.0
            0.0 0.0 0.0 3.0 0.0 0.0
            0.0 0.0 0.0 1.5 0.5 0.0
        ]
        w_h = [1.0, 2.0, 3.0, 4.0]
        h_e_cpu = TP.EnergyHistogram(zeros(5), 0.0, 5.0)
        TP.accumulate_energy!(h_e_cpu, xv_h, 2.0; weights = w_h)
        # Energies: 1.0 (bin 2, w=1), 4.0 (bin 5, w=2), 9.0 (outside), 2.5 (bin 3, w=4)
        @test h_e_cpu.counts == [0.0, 1.0, 4.0, 0.0, 2.0]

        h_e_jl = TP.EnergyHistogram(JLArray(zeros(5)), 0.0, 5.0)
        TP.accumulate_energy!(h_e_jl, JLArray(xv_h), 2.0, JLBackend(); weights = JLArray(w_h))
        @test Array(h_e_jl.counts) ≈ h_e_cpu.counts

        h_log_cpu = TP.EnergyHistogram(zeros(2), 0.1, 10.0; log_scale = true)
        TP.accumulate_energy!(h_log_cpu, xv_h, 2.0)
        h_log_jl = TP.EnergyHistogram(JLArray(zeros(2)), 0.1, 10.0; log_scale = true)
        TP.accumulate_energy!(h_log_jl, JLArray(xv_h), 2.0, JLBackend())
        @test Array(h_log_jl.counts) == h_log_cpu.counts

        h_vdf_cpu = TP.VDFHistogram(zeros(2, 2, 2), (0.0, 0.0, -1.0), (4.0, 2.0, 1.0))
        TP.accumulate_vdf!(h_vdf_cpu, xv_h; weights = w_h)
        h_vdf_jl = TP.VDFHistogram(JLArray(zeros(2, 2, 2)), (0.0, 0.0, -1.0), (4.0, 2.0, 1.0))
        TP.accumulate_vdf!(h_vdf_jl, JLArray(xv_h), JLBackend(); weights = JLArray(w_h))
        @test Array(h_vdf_jl.counts) ≈ h_vdf_cpu.counts
    end
end

end # module test_gpu_features
