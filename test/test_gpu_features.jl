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

struct _CustomForcedParam{Q, M, EF, BF, FF}
    q2m::Q
    m::M
    E::EF
    B::BF
    F::FF
end

struct _CustomForcedRelParam{Q, M, EF, BF, FF, C}
    q2m::Q
    m::M
    E::EF
    B::BF
    F::FF
    c::C
end

struct _CustomPlainParam{Q, EF, BF}
    q2m::Q
    E::EF
    B::BF
end

struct _CustomMassParam{Q, M, EF, BF}
    q2m::Q
    m::M
    E::EF
    B::BF
end

struct _CustomPlainRelParam{Q, EF, BF, C}
    q2m::Q
    E::EF
    B::BF
    c::C
end

struct _CustomMassRelParam{Q, M, EF, BF, C}
    q2m::Q
    m::M
    E::EF
    B::BF
    c::C
end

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
        let docs_meta = Base.Docs.meta(TP),
                ah_doc = join(
                first(values(docs_meta[Base.Docs.Binding(TP, :AdaptiveHybrid)].docs)).text,
                "\n",
            ),
                ac_doc = join(
                first(
                    values(
                        docs_meta[Base.Docs.Binding(TP, :AbstractAdiabaticityCriterion)].docs,
                    ),
                ).text,
                "\n",
            )
            @test occursin("Hybrid algorithm", ah_doc)
            @test occursin("Abstract supertype for zero-size adiabaticity", ac_doc)
        end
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

        # Safe binning on non-finite / out-of-range inputs and column validation
        for bad_val in (NaN, Inf, -Inf, 1.0e200, -1.0e200)
            @test TP.energy_bin(h_e_cpu, bad_val) == Int32(0)
            @test TP.energy_bin(h_log_cpu, bad_val) == Int32(0)
            @test TP.vdf_bin(h_vdf_cpu, SA[bad_val, 0.0, 0.0]) == Int32(0)
        end
        xv_bad = zeros(2, 5)
        @test_throws DimensionMismatch TP.accumulate_energy!(h_e_cpu, xv_bad, 1.0)
        @test_throws DimensionMismatch TP.accumulate_vdf!(h_vdf_cpu, xv_bad)
        @test_throws DimensionMismatch TP.accumulate_energy!(
            h_e_jl, JLArray(xv_bad), 1.0, JLBackend()
        )
        @test_throws DimensionMismatch TP.accumulate_vdf!(
            h_vdf_jl, JLArray(xv_bad), JLBackend()
        )

        # GPUNonUniformAxis boundary Jacobians with ClampExtrap and WrapExtrap
        x_nu = [0.0, 0.4, 1.2, 2.5]
        y_nu = [0.0, 1.0, 2.0]
        z_nu = [0.0, 1.0, 2.0]
        B_nu = [SA[2xi + yj, -yj + zk, xi + 3zk] for xi in x_nu, yj in y_nu, zk in z_nu]
        J_exact = SA[2.0 1.0 0.0; 0.0 -1.0 1.0; 1.0 0.0 3.0]
        g_clamp = TP._to_gpu_grid(
            build_interpolator(B_nu, x_nu, y_nu, z_nu, 1, TP.ClampExtrap()), CPU()
        )
        for pt in (SA[0.0, 0.5, 0.5], SA[2.5, 0.5, 0.5])
            v_nu, J_nu = TP.value_and_jacobian(g_clamp, pt)
            @test v_nu ≈ g_clamp(pt) rtol = 1.0e-12
            @test J_nu ≈ J_exact rtol = 1.0e-12
        end
        for pt in (SA[-0.2, 0.5, 0.5], SA[2.7, 0.5, 0.5])
            v_nu, J_nu = TP.value_and_jacobian(g_clamp, pt)
            @test v_nu ≈ g_clamp(pt) rtol = 1.0e-12
            @test all(iszero, J_nu[:, 1])
            @test J_nu[:, 2:3] ≈ J_exact[:, 2:3] rtol = 1.0e-12
        end
        g_wrap = TP._to_gpu_grid(
            build_interpolator(B_nu, x_nu, y_nu, z_nu, 1, TP.WrapExtrap()), CPU()
        )
        for pt in (SA[0.0, 0.5, 0.5], SA[2.5, 0.5, 0.5])
            v_nu, J_nu = TP.value_and_jacobian(g_wrap, pt)
            @test v_nu ≈ g_wrap(pt) rtol = 1.0e-12
            @test J_nu ≈ J_exact rtol = 1.0e-12
        end
        for pt in (SA[-0.2, 0.5, 0.5], SA[2.7, 0.5, 0.5])
            v_nu, J_nu = TP.value_and_jacobian(g_wrap, pt)
            @test v_nu ≈ g_wrap(pt) rtol = 1.0e-12
            @test J_nu ≈ ForwardDiff.jacobian(g_wrap, pt) rtol = 1.0e-12
        end

        # Boundary validation, callable predicates, strict periodic hi, and subcycling guards
        @test_throws ArgumentError TP.PeriodicBox((0.0, 0.0), (1.0, 1.0, 1.0))
        @test_throws ArgumentError TP.ReflectingBox((0.0, 0.0, 0.0), (1.0, 1.0))
        @test_throws ArgumentError TP.AbsorbingBox((0.0, 0.0), (1.0, 1.0))
        @test_throws ArgumentError TP.AbsorbingSphere(1.0; center = (0.0, 0.0))
        pb_edge = TP.PeriodicBox((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
        rb_edge = TP.ReflectingBox((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
        @test !pb_edge(SA[5.0, 0.0, 0.0, 0.0, 0.0, 0.0], nothing, 0.0)
        @test !rb_edge(SA[5.0, 0.0, 0.0, 0.0, 0.0, 0.0], nothing, 0.0)
        r_wrap, _, _ = TP.apply_boundary(
            SA[prevfloat(0.0), 1.0, 0.5], SA[0.0, 0.0, 0.0], pb_edge
        )
        @test 0.0 <= r_wrap[1] < 1.0 && r_wrap[2] == 0.0

        @test_throws ArgumentError TP.trace_first_crossing!(
            out_cpu, xv_in, p, (0.0, 2.0), 0.1, det, AdaptiveBoris(); backend = CPU()
        )
        xv_sub = Float64[0.0 0.0 0.0 1.0 0.0 0.0]
        @test_throws ArgumentError TP.trace_boris_subcycled!(
            similar(xv_sub), xv_sub, p, 0.1, 0.0, 1, AdaptiveBoris(); backend = CPU()
        )
        # Huge ω * dt_macro / safety (> typemax(Int)) must clamp to k_max cleanly
        p_stiff = (;
            q2m = 1.0e-20,
            E = (r, t) -> SA[0.0, 0.0, 0.0],
            B = (r, t) -> SA[0.0, 0.0, 1.0e30],
        )
        xv_stiff_out = similar(xv_sub)
        TP.trace_boris_subcycled!(
            xv_stiff_out, xv_sub, p_stiff, 1.0e20, 0.0, 1, Boris();
            k_max = 16, backend = CPU()
        )
        @test all(isfinite, xv_stiff_out)

        # EnsembleKernel ForwardDiff with F closure and matching-primal Dual q2m override
        d_f = ForwardDiff.derivative(1.0e-3) do f0
            pf = prepare(;
                E = zero_E, B = uniform_B, F = (r, t) -> SA[f0, 0.0, 0.0], species = Proton
            )
            epr = EnsembleProblem(
                TraceProblem(SA[0.0, 0.0, 0.0, 0.0, 0.0, 0.0], (0.0, 1.0e-6), pf)
            )
            raw = solve(
                epr, Boris(), EnsembleKernel();
                trajectories = 2, dt = 1.0e-7, raw_output = true
            )
            return raw.u[1, 1, end]
        end
        @test isfinite(d_f) && d_f > 0.0

        d_q2m = ForwardDiff.derivative(0.0) do dq
            q_base = TP.Proton.q / TP.Proton.m
            pf = prepare(; E = zero_E, B = uniform_B, species = Proton)
            epr = EnsembleProblem(
                TraceProblem(SA[0.0, 0.0, 0.0, 1.0e4, 0.0, 0.0], (0.0, 1.0e-7), pf);
                prob_func = (pr, ctx) -> ctx.sim_id == 2 ?
                    remake(pr; p = (; pr.p..., q2m = q_base + dq)) : pr,
            )
            raw = solve(
                epr, Boris(), EnsembleKernel();
                trajectories = 2, dt = 1.0e-8, raw_output = true
            )
            return raw.u[2, 2, end]
        end
        @test isfinite(d_q2m) && abs(d_q2m) > 0.0

        # Custom non-NamedTuple structs with F and m preserve force in solve & backward pass
        F_cust = (r, t) -> SA[0.0, 0.0, 4.0]
        B_2arg = (r, t) -> uniform_B(r)
        p_cf = _CustomForcedParam(0.0, 2.0, (r, t) -> SA[0.0, 0.0, 0.0], B_2arg, F_cust)
        prob_cf = TraceProblem(SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 2.0), p_cf)
        sol_cf = solve(prob_cf, Boris(); dt = 0.05)
        @test sol_cf.u[end][3] ≈ 4.0 atol = 1.0e-12
        @test sol_cf.u[end][6] ≈ 4.0 atol = 1.0e-12

        p_cfr = _CustomForcedRelParam(
            1.0, 2.0, (r, t) -> SA[0.0, 1.0, 0.0], B_2arg, F_cust, 100.0
        )
        prob_cfr = TraceProblem{RelativisticOrbit}(
            SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p_cfr
        )
        sol_cfr_b = solve(prob_cfr, Boris(); dt = 0.01)
        sol_cfr_v = solve(prob_cfr, Vay(); dt = 0.01)
        @test sol_cfr_v.u[end] ≈ sol_cfr_b.u[end] rtol = 1.0e-3

        det_back = TP.PlaneDetector(SA[-100.0e3, 0.0, 0.0], SA[1.0, 0.0, 0.0])
        f_src_back(v) = exp(-sum(abs2, v) / (100.0e3)^2)
        p_vdf_cf_rel = _CustomForcedRelParam(
            TP.Proton.q / TP.Proton.m, TP.Proton.m,
            (r, t) -> SA[0.0, 0.0, 0.0], (r, t) -> SA[0.0, 0.0, 1.0e-9],
            (r, t) -> SA[0.0, 0.0, 1.0e-22], 1.0e5,
        )
        p_vdf_nt = (;
            q2m = p_vdf_cf_rel.q2m, m = p_vdf_cf_rel.m,
            E = p_vdf_cf_rel.E, B = p_vdf_cf_rel.B, F = p_vdf_cf_rel.F,
        )
        vdf_cf = vdf_backward_trace(
            p_vdf_cf_rel, -200.0e3, det_back, f_src_back;
            v_range = 200.0e3, dv = 100.0e3, dt = 0.05,
            tspan = (0.0, -4.0), adaptive = false, alg = Boris()
        )
        vdf_nt = vdf_backward_trace(
            p_vdf_nt, -200.0e3, det_back, f_src_back;
            v_range = 200.0e3, dv = 100.0e3, dt = 0.05,
            tspan = (0.0, -4.0), adaptive = false, alg = Boris()
        )
        @test any(>(0), vdf_cf.f)
        @test vdf_cf.f ≈ vdf_nt.f rtol = 1.0e-12

        # prob_func changing external force F in EnsembleKernel is rejected
        p_unforced = prepare(; E = zero_E, B = uniform_B, species = Proton)
        eprob_bad_F = EnsembleProblem(
            TraceProblem(SA[0.0, 0.0, 0.0, 1.0e4, 0.0, 0.0], (0.0, 1.0e-6), p_unforced);
            prob_func = (pr, ctx) -> remake(
                pr; p = prepare(; E = zero_E, B = uniform_B, F = F_cust, species = Proton)
            ),
        )
        @test_throws ArgumentError solve(
            eprob_bad_F, Boris(), EnsembleKernel(); trajectories = 2, dt = 1.0e-7
        )

        # Non-raw multi-species EnsembleKernel attaches per-particle props to sol.prob.p
        props_ep = [ParticleProps(TP.Proton), ParticleProps(TP.Electron)]
        eprob_ep = EnsembleProblem(
            TraceProblem(SA[0.0, 0.0, 0.0, 1.0e4, 0.0, 0.0], (0.0, 1.0e-8), p_unforced)
        )
        sol_ep_cpu = solve(
            eprob_ep, Boris(), CPU(); trajectories = 2, dt = 1.0e-10, props = props_ep
        )
        @test sol_ep_cpu.u[1].prob.p.m == TP.Proton.m
        @test sol_ep_cpu.u[2].prob.p.m == TP.Electron.m
        @test sol_ep_cpu.u[2].prob.p.q ≈ TP.Electron.q
        @test TP.get_energy(sol_ep_cpu.u[2])[end] ≈
            0.5 * TP.Electron.m * sum(abs2, sol_ep_cpu.u[2].u[end][SA[4, 5, 6]]) /
            abs(TP.Electron.q)
        sol_ep_jl = solve(
            eprob_ep, Boris(), JLBackend();
            trajectories = 2, dt = 1.0e-10, props = JLArray(props_ep),
        )
        @test sol_ep_jl.u[2].prob.p.m == TP.Electron.m
        @test TP.get_energy(sol_ep_jl.u[2])[end] ≈
            0.5 * TP.Electron.m * sum(abs2, sol_ep_jl.u[2].u[end][SA[4, 5, 6]]) /
            abs(TP.Electron.q)

        # Host-initialized EnsembleKernel with device_output=true, save_start=true, save_everystep=false
        u0_start_1 = SA[0.0, 0.0, 0.0, 1.0e4, 0.0, 0.0]
        u0_start_2 = SA[1.0, 0.0, 0.0, 2.0e4, 0.0, 0.0]
        eprob_dev_start = EnsembleProblem(
            TraceProblem(u0_start_1, (0.0, 1.0e-8), p_unforced);
            prob_func = (pr, ctx) -> ctx.sim_id == 2 ? remake(pr; u0 = u0_start_2) : pr,
        )
        raw_dev_start = solve(
            eprob_dev_start, Boris(), JLBackend();
            trajectories = 2, dt = 1.0e-9, save_start = true, save_everystep = false,
            raw_output = true, device_output = true,
        )
        @test raw_dev_start.u isa JLArray
        u_dev_start_h = Array(raw_dev_start.u)
        @test size(u_dev_start_h) == (2, 6, 2)
        @test u_dev_start_h[1, :, 1] ≈ collect(u0_start_1)
        @test u_dev_start_h[2, :, 1] ≈ collect(u0_start_2)
        raw_host_ref = solve(
            eprob_dev_start, Boris(), CPU();
            trajectories = 2, dt = 1.0e-9, save_start = true, save_everystep = false,
            raw_output = true,
        )
        @test u_dev_start_h ≈ raw_host_ref.u

        # Slow relativistic kinetic energy avoids cancellation in EnergyHistogram
        @test TP._kinetic_energy(SA[1.0, 0.0, 0.0], 1.0, TP.c) ≈ 0.5 rtol = 1.0e-12
        h_slow_cpu = TP.EnergyHistogram(zeros(4), 0.1, 1.0; log_scale = true)
        xv_slow = [0.0 0.0 0.0 1.0 0.0 0.0]
        TP.accumulate_energy!(h_slow_cpu, xv_slow, 1.0; c = TP.c)
        @test sum(h_slow_cpu.counts) == 1.0
        h_slow_jl = TP.EnergyHistogram(JLArray(zeros(4)), 0.1, 1.0; log_scale = true)
        TP.accumulate_energy!(h_slow_jl, JLArray(xv_slow), 1.0, JLBackend(); c = TP.c)
        @test Array(h_slow_jl.counts) == h_slow_cpu.counts
    end

    @testset "Coverage of Edge Cases, Adaptation, and Kernels" begin
        ka_ext = Base.get_extension(TP, :TestParticleKernelAbstractionsExt)
        @test ka_ext !== nothing

        # src/utility/gpu_grid.jl & src/prepare.jl: GPUGridSlab Jacobian + NaN/FillExtrap + get_magnetic_properties
        x = -2.0:1.0:2.0
        y = -2.0:1.0:2.0
        z = -2.0:1.0:2.0
        B1_arr = [SA[2xi + yj, 3yj - zk, 1.0 + 0.5xi] for xi in x, yj in y, zk in z]
        B2_arr = [SA[4xi + yj, 3yj - 2zk, 2.0 + xi] for xi in x, yj in y, zk in z]
        fi1 = build_interpolator(B1_arr, x, y, z, 1, TP.ClampExtrap())
        fi2 = build_interpolator(B2_arr, x, y, z, 1, TP.ClampExtrap())
        g1 = TP._to_gpu_grid(fi1, CPU())
        g2 = TP._to_gpu_grid(fi2, CPU())
        slab = TP.GPUGridSlab(g1, g2, 0.0, 1.0)
        pt = SA[0.3, -0.4, 0.7]
        val_s, J_s = TP.value_and_jacobian(slab, pt, 0.25)
        v1, J1 = TP.value_and_jacobian(g1, pt)
        v2, J2 = TP.value_and_jacobian(g2, pt)
        @test val_s ≈ 0.75 .* v1 .+ 0.25 .* v2 rtol = 1.0e-12
        @test J_s ≈ 0.75 .* J1 .+ 0.25 .* J2 rtol = 1.0e-12

        fi_fill = build_interpolator(B1_arr, x, y, z, 1, TP.FillExtrap(NaN))
        g_fill = TP._to_gpu_grid(fi_fill, CPU())
        v_nan_u, J_nan_u = TP.value_and_jacobian(g_fill, SA[NaN, 0.0, 0.0])
        @test all(isnan, v_nan_u) && iszero(J_nan_u)

        x_nu = [0.0, 0.5, 1.5, 3.0]
        y_nu = [0.0, 1.0, 2.0]
        z_nu = [0.0, 1.0, 2.0]
        B_nu = [SA[xi + yj, yj + zk, 1.0 + zk] for xi in x_nu, yj in y_nu, zk in z_nu]
        g_nu_fill = TP._to_gpu_grid(
            build_interpolator(B_nu, x_nu, y_nu, z_nu, 1, TP.FillExtrap(NaN)), CPU()
        )
        v_nan_nu, J_nan_nu = TP.value_and_jacobian(g_nu_fill, SA[NaN, 0.5, 0.5])
        v_oob_nu, J_oob_nu = TP.value_and_jacobian(g_nu_fill, SA[-0.5, 0.5, 0.5])
        @test all(isnan, v_nan_nu) && iszero(J_nan_nu)
        @test all(isnan, v_oob_nu) && iszero(J_oob_nu)

        mp_g = TP.get_magnetic_properties(pt, 0.25, g1)
        mp_s = TP.get_magnetic_properties(pt, 0.25, slab)
        mp_fg = TP.get_magnetic_properties(pt, 0.25, prepare(; B = g1).B)
        mp_fs = TP.get_magnetic_properties(pt, 0.25, prepare(; B = slab).B)
        @test mp_fg.∇B ≈ mp_g.∇B rtol = 1.0e-12
        @test mp_fs.∇B ≈ mp_s.∇B rtol = 1.0e-12
        @test BorisPushers.adapt_field_to_gpu(slab, CPU()) === slab
        @test BorisPushers.adapt_field_to_gpu(slab, JLBackend()).g1.data isa JLArray

        # ext/TestParticleKernelAbstractionsExt.jl: adaptation, validation, & kernels
        @test ka_ext._sync(CPU()) === nothing
        @test ka_ext._adapt_gc_field(TP.ZeroField(), CPU()) === TP.ZeroField()
        @test ka_ext._adapt_gc_field(TP.ZeroField(), JLBackend()) === TP.ZeroField()
        @test ka_ext._adapt_gc_field(slab, CPU()) === slab
        @test ka_ext._adapt_gc_field(slab, JLBackend()).g1.data isa JLArray
        @test ka_ext._adapt_gc_field(fi1, CPU()) === fi1
        @test ka_ext._adapt_gc_field(fi1, JLBackend()) isa TP.GPUGrid
        f_wrap = prepare(; B = fi1).B
        @test ka_ext._adapt_gc_field(f_wrap, CPU()) === f_wrap
        @test ka_ext._adapt_gc_field(f_wrap, JLBackend()).field_function isa TP.GPUGrid
        pf_gc = TP.PerpField(TP.ZeroField(), fi1)
        @test ka_ext._adapt_gc_field(pf_gc, CPU()) === pf_gc
        @test ka_ext._adapt_gc_field(pf_gc, JLBackend()).B.field_function isa TP.GPUGrid
        fn_plain(r, t) = SA[0.0, 0.0, 1.0]
        @test ka_ext._adapt_gc_field(fn_plain, CPU()) === fn_plain
        @test ka_ext._adapt_gc_field(fn_plain, JLBackend()) === fn_plain

        y0_gc = Float64[0.1 0.1 0.1 1.0e3 1.0e-15; -0.1 0.2 0.0 2.0e3 1.0e-15]
        y_out_gc = similar(y0_gc)
        p_gc_slab = prepare(; E = TP.ZeroField(), B = slab, species = Proton)
        @test_throws ArgumentError TP.trace_gc_kernel!(y_out_gc, y0_gc, p_gc_slab, 1.0e-5, 0.0, -1)
        @test_throws DimensionMismatch TP.trace_gc_kernel!(
            zeros(2, 6), zeros(2, 6), p_gc_slab, 1.0e-5, 0.0, 1
        )
        @test_throws DimensionMismatch TP.trace_gc_kernel!(
            zeros(3, 5), y0_gc, p_gc_slab, 1.0e-5, 0.0, 1
        )
        p_gc_F = prepare(;
            E = TP.ZeroField(), B = slab, F = (r, t) -> SA[1.0, 0.0, 0.0], species = Proton
        )
        @test_throws ArgumentError TP.trace_gc_kernel!(y_out_gc, y0_gc, p_gc_F, 1.0e-5, 0.0, 1)
        @test_throws DimensionMismatch TP.trace_gc_kernel!(
            y_out_gc, y0_gc, p_gc_slab, 1.0e-5, 0.0, 1; status = zeros(Int32, 1)
        )
        y0_gc_empty = zeros(0, 5)
        st_empty = Int32[]
        @test TP.trace_gc_kernel!(
            y0_gc_empty, y0_gc_empty, p_gc_slab, 1.0e-5, 0.0, 1; status = st_empty
        ) === y0_gc_empty

        # trace_gc_kernel! status cleared even with default isoutside, and isoutside with status === nothing
        st_dirty = Int32[7, 9]
        TP.trace_gc_kernel!(
            y_out_gc, y0_gc, p_gc_slab, 1.0e-6, 0.0, 2; status = st_dirty, backend = CPU()
        )
        @test all(iszero, st_dirty)
        box_out = TP.AbsorbingBox((-0.5, -2.0, -2.0), (0.5, 2.0, 2.0))
        y_chk_cpu = similar(y0_gc)
        TP.trace_gc_kernel!(
            y_chk_cpu, y0_gc, p_gc_slab, 1.0e-5, 0.0, 3;
            isoutside = box_out, status = nothing, backend = CPU()
        )
        y_chk_jl = JLArray(y0_gc)
        TP.trace_gc_kernel!(
            y_chk_jl, JLArray(y0_gc), p_gc_slab, 1.0e-5, 0.0, 3;
            isoutside = box_out, status = nothing
        )
        @test Array(y_chk_jl) ≈ y_chk_cpu rtol = 1.0e-12

        p_gc_perp = (;
            q = TP.Proton.q,
            q2m = TP.Proton.q / TP.Proton.m,
            E = TP.PerpField((r, t) -> SA[1.0e-4, 0.0, 0.0], slab),
            B = slab,
        )
        y_perp_cpu = similar(y0_gc)
        y_perp_jl = JLArray(zeros(size(y0_gc)))
        TP.trace_gc_kernel!(y_perp_cpu, y0_gc, p_gc_perp, 1.0e-6, 0.0, 2; backend = CPU())
        TP.trace_gc_kernel!(y_perp_jl, JLArray(y0_gc), p_gc_perp, 1.0e-6, 0.0, 2)
        @test Array(y_perp_jl) ≈ y_perp_cpu rtol = 1.0e-12

        # Histograms: validation, 4-arg/3-arg CPU backend, n==0, weights mismatch, & atomic kernels
        @test_throws ArgumentError TP.EnergyHistogram(zeros(0), 0.0, 1.0)
        @test_throws ArgumentError TP.EnergyHistogram(zeros(2), 1.0, 1.0)
        @test_throws ArgumentError TP.EnergyHistogram(zeros(2), 0.0, 1.0; log_scale = true)
        @test_throws ArgumentError TP.VDFHistogram(zeros(0, 1, 1), (0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
        @test_throws ArgumentError TP.VDFHistogram(zeros(1, 1, 1), (1.0, 0.0, 0.0), (1.0, 1.0, 1.0))

        xv_h2 = Float64[0.0 0.0 0.0 1.0 0.0 0.0; 0.0 0.0 0.0 2.0 0.0 0.0; 0.0 0.0 0.0 3.0 0.0 0.0]
        w_h2 = [1.0, 2.0, 3.0]
        h_e1 = TP.EnergyHistogram(zeros(5), 0.0, 5.0)
        h_e2 = TP.EnergyHistogram(zeros(5), 0.0, 5.0)
        TP.accumulate_energy!(h_e1, xv_h2, 2.0, CPU(); weights = w_h2)
        TP.accumulate_energy!(h_e2, xv_h2, 2.0; weights = w_h2)
        @test h_e1.counts == h_e2.counts
        h_eu = TP.EnergyHistogram(zeros(5), 0.0, 5.0)
        TP.accumulate_energy!(h_eu, xv_h2, 2.0, CPU())
        @test sum(h_eu.counts) == 2.0

        h_v1 = TP.VDFHistogram(zeros(2, 2, 2), (0.0, -1.0, -1.0), (4.0, 1.0, 1.0))
        h_v2 = TP.VDFHistogram(zeros(2, 2, 2), (0.0, -1.0, -1.0), (4.0, 1.0, 1.0))
        TP.accumulate_vdf!(h_v1, xv_h2, CPU(); weights = w_h2)
        TP.accumulate_vdf!(h_v2, xv_h2; weights = w_h2)
        @test h_v1.counts == h_v2.counts
        h_vu = TP.VDFHistogram(zeros(2, 2, 2), (0.0, -1.0, -1.0), (4.0, 1.0, 1.0))
        TP.accumulate_vdf!(h_vu, xv_h2, CPU())
        @test sum(h_vu.counts) == 3.0

        xv_0 = zeros(0, 6)
        @test TP.accumulate_energy!(h_e1, xv_0, 2.0, CPU()) === h_e1.counts
        @test TP.accumulate_vdf!(h_v1, xv_0, CPU()) === h_v1.counts
        @test_throws DimensionMismatch TP.accumulate_energy!(h_e1, xv_h2, 2.0; weights = [1.0])
        @test_throws DimensionMismatch TP.accumulate_vdf!(h_v1, xv_h2; weights = [1.0])
        @test_throws DimensionMismatch TP.accumulate_energy!(h_e1, xv_h2, 2.0, CPU(); weights = [1.0])
        @test_throws DimensionMismatch TP.accumulate_vdf!(h_v1, xv_h2, CPU(); weights = [1.0])
        @test !ka_ext._supports_ka_atomic(CPU())
        @test !ka_ext._supports_ka_atomic(JLBackend())

        h_ea_w = TP.EnergyHistogram(zeros(Float64, 5), 0.0, 5.0)
        h_ea_u = TP.EnergyHistogram(zeros(Float64, 5), 0.0, 5.0)
        ke_at = ka_ext._energy_hist_atomic_kernel!(CPU(), 2)
        ke_at(h_ea_w.counts, xv_h2, h_ea_w.emin, h_ea_w.inv_de, h_ea_w.nbins, h_ea_w.log_scale, 2.0, nothing, w_h2; ndrange = 3)
        ke_at(h_ea_u.counts, xv_h2, h_ea_u.emin, h_ea_u.inv_de, h_ea_u.nbins, h_ea_u.log_scale, 2.0, nothing, nothing; ndrange = 3)
        KernelAbstractions.synchronize(CPU())
        @test h_ea_w.counts == h_e2.counts
        @test h_ea_u.counts == h_eu.counts

        h_va_w = TP.VDFHistogram(zeros(Float64, 2, 2, 2), (0.0, -1.0, -1.0), (4.0, 1.0, 1.0))
        h_va_u = TP.VDFHistogram(zeros(Float64, 2, 2, 2), (0.0, -1.0, -1.0), (4.0, 1.0, 1.0))
        kv_at = ka_ext._vdf_hist_atomic_kernel!(CPU(), 2)
        kv_at(h_va_w.counts, xv_h2, h_va_w.v0, h_va_w.inv_dv, h_va_w.nbins, w_h2; ndrange = 3)
        kv_at(h_va_u.counts, xv_h2, h_va_u.v0, h_va_u.inv_dv, h_va_u.nbins, nothing; ndrange = 3)
        KernelAbstractions.synchronize(CPU())
        @test h_va_w.counts == h_v2.counts
        @test h_va_u.counts == h_vu.counts

        # ext/TestParticleBorisPushersExt.jl: custom plain/mass structs, trace_first_crossing!, trace_boris_subcycled!
        B_2arg_c = (r, t) -> SA[0.0, 0.0, 1.0e-8]
        E_zero_2 = (r, t) -> SA[0.0, 0.0, 0.0]
        p_cp = _CustomPlainParam(1.0, E_zero_2, B_2arg_c)
        p_cm = _CustomMassParam(1.0, 2.0, E_zero_2, B_2arg_c)
        p_cpr_nc = _CustomPlainRelParam(1.0, E_zero_2, B_2arg_c, 100.0)
        p_cmr_nc = _CustomMassRelParam(1.0, 2.0, E_zero_2, B_2arg_c, 100.0)
        u_cp = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        @test length(solve(TraceProblem(u_cp, (0.0, 0.2), p_cp), Boris(); dt = 0.05).u) > 1
        @test length(solve(TraceProblem(u_cp, (0.0, 0.2), p_cm), Boris(); dt = 0.05).u) > 1
        @test length(solve(TraceProblem{RelativisticOrbit}(u_cp, (0.0, 0.2), p_cpr_nc), Vay(); dt = 0.05).u) > 1
        @test length(solve(TraceProblem{RelativisticOrbit}(u_cp, (0.0, 0.2), p_cmr_nc), Vay(); dt = 0.05).u) > 1

        det_b = TP.PlaneDetector(SA[-100.0e3, 0.0, 0.0], SA[1.0, 0.0, 0.0])
        f_b(v) = exp(-sum(abs2, v) / (100.0e3)^2)
        p_vr_plain = _CustomPlainRelParam(
            TP.Proton.q / TP.Proton.m, E_zero_2, (r, t) -> SA[0.0, 0.0, 1.0e-9], 1.0e5
        )
        p_vr_mass = _CustomMassRelParam(
            TP.Proton.q / TP.Proton.m, TP.Proton.m, E_zero_2, (r, t) -> SA[0.0, 0.0, 1.0e-9], 1.0e5
        )
        @test any(
            >(0),
            vdf_backward_trace(
                p_vr_plain, -200.0e3, det_b, f_b;
                v_range = 200.0e3, dv = 100.0e3, dt = 0.05, tspan = (0.0, -4.0), adaptive = false, alg = Boris()
            ).f,
        )
        @test any(
            >(0),
            vdf_backward_trace(
                p_vr_mass, -200.0e3, det_b, f_b;
                v_range = 200.0e3, dv = 100.0e3, dt = 0.05, tspan = (0.0, -4.0), adaptive = false, alg = Boris()
            ).f,
        )

        # trace_first_crossing! validation, host props adapted to JLBackend, & isoutside on JLBackend
        p_tf = prepare(; E = zero_E, B = uniform_B, species = Proton)
        xv_tf = Float64[0.0 0.0 0.0 2.0 0.0 0.0; 0.0 0.0 0.0 1.0 0.0 0.0]
        out_tf = similar(xv_tf)
        det_tf = TP.PlaneDetector(SA[1.0, 0.0, 0.0], SA[1.0, 0.0, 0.0])
        @test_throws ArgumentError TP.trace_first_crossing!(out_tf, xv_tf, p_tf, (0.0, 2.0), 0.0, det_tf)
        @test_throws DimensionMismatch TP.trace_first_crossing!(zeros(2, 5), zeros(2, 5), p_tf, (0.0, 2.0), 0.1, det_tf)
        @test_throws DimensionMismatch TP.trace_first_crossing!(zeros(3, 6), xv_tf, p_tf, (0.0, 2.0), 0.1, det_tf)
        @test_throws DimensionMismatch TP.trace_first_crossing!(out_tf, xv_tf, p_tf, (0.0, 2.0), 0.1, det_tf; props = [ParticleProps(Proton)])
        @test TP.trace_first_crossing!(zeros(0, 6), zeros(0, 6), p_tf, (0.0, 2.0), 0.1, det_tf) isa Matrix

        props_tf = [ParticleProps(0.0, 1.0), ParticleProps(0.0, 2.0)]
        box_tf = TP.AbsorbingBox((-0.1, -1.0, -1.0), (1.5, 1.0, 1.0))
        out_tf_jl = JLArray(zeros(2, 6))
        TP.trace_first_crossing!(
            out_tf_jl, JLArray(xv_tf), p_tf, (0.0, 2.0), 0.1, det_tf, Boris();
            isoutside = box_tf, props = props_tf,
        )
        TP.trace_first_crossing!(
            out_tf, xv_tf, p_tf, (0.0, 2.0), 0.1, det_tf, Boris();
            isoutside = box_tf, props = props_tf, backend = CPU(),
        )
        @test Array(out_tf_jl) ≈ out_tf

        # trace_boris_subcycled! validation, k=1 branch, absorbing break, & host props on JLBackend
        xv_s = Float64[0.0 0.0 0.0 2.0 0.0 0.0; 0.0 0.0 0.0 1.0 0.0 0.0]
        out_s = similar(xv_s)
        @test_throws ArgumentError TP.trace_boris_subcycled!(out_s, xv_s, p_tf, 0.1, 0.0, -1)
        @test_throws ArgumentError TP.trace_boris_subcycled!(out_s, xv_s, p_tf, 0.1, 0.0, 1; k_max = 0)
        @test_throws ArgumentError TP.trace_boris_subcycled!(out_s, xv_s, p_tf, 0.1, 0.0, 1; safety = 0.0)
        @test_throws DimensionMismatch TP.trace_boris_subcycled!(zeros(2, 5), zeros(2, 5), p_tf, 0.1, 0.0, 1)
        @test_throws DimensionMismatch TP.trace_boris_subcycled!(zeros(3, 6), xv_s, p_tf, 0.1, 0.0, 1)
        @test_throws DimensionMismatch TP.trace_boris_subcycled!(out_s, xv_s, p_tf, 0.1, 0.0, 1; props = [ParticleProps(Proton)])
        @test TP.trace_boris_subcycled!(zeros(0, 6), zeros(0, 6), p_tf, 0.1, 0.0, 1) isa Matrix

        ab_sub = TP.AbsorbingBox((-1.0, -1.0, -1.0), (0.5, 1.0, 1.0))
        out_s_cpu = similar(xv_s)
        out_s_jl = JLArray(zeros(2, 6))
        TP.trace_boris_subcycled!(
            out_s_cpu, xv_s, p_tf, 1.0e-12, 0.0, 5, Boris();
            boundary = ab_sub, props = props_tf, backend = CPU(),
        )
        TP.trace_boris_subcycled!(
            out_s_jl, JLArray(xv_s), p_tf, 1.0e-12, 0.0, 5, Boris();
            boundary = ab_sub, props = props_tf,
        )
        @test Array(out_s_jl) ≈ out_s_cpu
        out_abs_cpu = similar(xv_s)
        out_abs_jl = JLArray(zeros(2, 6))
        TP.trace_boris_subcycled!(
            out_abs_cpu, xv_s, p_tf, 0.4, 0.0, 5, Boris();
            boundary = ab_sub, props = props_tf, backend = CPU(),
        )
        TP.trace_boris_subcycled!(
            out_abs_jl, JLArray(xv_s), p_tf, 0.4, 0.0, 5, Boris();
            boundary = ab_sub, props = props_tf,
        )
        @test Array(out_abs_jl) ≈ out_abs_cpu
        @test out_abs_cpu[1, 1] > 0.5 && out_abs_cpu[1, 1] < 2.0

        # src/utility/boundaries.jl: OpenBoundary, invalid box/sphere constructors, Absorbing apply_boundary
        ob = TP.OpenBoundary()
        @test !TP.is_outside(SA[0.0, 0.0, 0.0], ob)
        @test TP.apply_boundary(SA[1.0, 2.0, 3.0], SA[4.0, 5.0, 6.0], ob) ===
            (SA[1.0, 2.0, 3.0], SA[4.0, 5.0, 6.0], false)
        @test !ob(SA[0.0, 0.0, 0.0, 0.0, 0.0, 0.0], nothing, 0.0)
        @test_throws ArgumentError TP.PeriodicBox((1.0, 0.0, 0.0), (1.0, 1.0, 1.0))
        @test_throws ArgumentError TP.ReflectingBox((0.0, 1.0, 0.0), (1.0, 0.0, 1.0))
        @test_throws ArgumentError TP.AbsorbingBox((0.0, 0.0, 1.0), (1.0, 1.0, 1.0))
        @test_throws ArgumentError TP.AbsorbingSphere(0.0)
        ab_cov = TP.AbsorbingBox((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
        as_cov = TP.AbsorbingSphere(1.0)
        @test TP.apply_boundary(SA[0.5, 0.5, 0.5], SA[1.0, 0.0, 0.0], ab_cov)[3] == false
        @test TP.apply_boundary(SA[1.5, 0.5, 0.5], SA[1.0, 0.0, 0.0], ab_cov)[3] == true
        @test TP.apply_boundary(SA[0.5, 0.0, 0.0], SA[1.0, 0.0, 0.0], as_cov)[3] == false
        @test TP.apply_boundary(SA[1.5, 0.0, 0.0], SA[1.0, 0.0, 0.0], as_cov)[3] == true

        # Issue #8: trace_boris_subcycled! ForwardDiff w.r.t. Dual q2m (param & ParticleProps)
        f_sub_q2m(q2m) = begin
            p_ad = (; q2m, m = 1.0, E = (r, t) -> SA[0.0, 0.0, 0.0], B = (r, t) -> SA[0.0, 0.0, 1.0])
            xv0 = Float64[0.0 0.0 0.0 1.0 0.0 0.0]
            xv_out = zeros(typeof(q2m), 1, 6)
            TP.trace_boris_subcycled!(xv_out, xv0, p_ad, 0.1, 0.0, 2, Boris(); backend = CPU())
            return xv_out[1, 2]
        end
        f_sub_props(q2m) = begin
            p_ad = (; q2m = 0.0, m = 1.0, E = (r, t) -> SA[0.0, 0.0, 0.0], B = (r, t) -> SA[0.0, 0.0, 1.0])
            xv0 = Float64[0.0 0.0 0.0 1.0 0.0 0.0]
            xv_out = zeros(typeof(q2m), 1, 6)
            TP.trace_boris_subcycled!(
                xv_out, xv0, p_ad, 0.1, 0.0, 2, Boris();
                props = [ParticleProps(q2m, 1.0)], backend = CPU(),
            )
            return xv_out[1, 2]
        end
        dq_fd = (f_sub_q2m(1.0 + 1.0e-7) - f_sub_q2m(1.0 - 1.0e-7)) / 2.0e-7
        @test ForwardDiff.derivative(f_sub_q2m, 1.0) ≈ dq_fd rtol = 1.0e-6
        @test ForwardDiff.derivative(f_sub_props, 1.0) ≈ dq_fd rtol = 1.0e-6

        # Issue #9: device-resident u0 does not probe placeholder prob.u0
        B_guard_dev(r, t) = r[1] < 0.5 ?
            throw(DomainError(r[1], "placeholder prob.u0 probed")) :
            SA[0.0, 0.0, 1.0e-8]
        p_guard_dev = prepare(; B = B_guard_dev, species = Proton)
        prob_guard_dev = TraceProblem(SA[0.0, 0.0, 0.0, 1.0e4, 0.0, 0.0], (0.0, 1.0e-6), p_guard_dev)
        u0_dev_good = JLArray(Float64[1.0 0.0 0.0 1.0e4 0.0 0.0; 1.2 0.0 0.0 1.0e4 0.0 0.0])
        JLArrays.allowscalar(false)
        res_guard_dev = try
            solve(
                EnsembleProblem(prob_guard_dev), Boris(), JLBackend();
                trajectories = 2, dt = 1.0e-7, u0 = u0_dev_good,
                raw_output = true, device_output = true,
            )
        finally
            JLArrays.allowscalar(true)
        end
        @test Array(res_guard_dev.u)[1, 1, 1] ≈ 1.0

        # Issue #10: AbsorbingSphere at extreme scales without overflow/underflow
        as_huge = TP.AbsorbingSphere(1.0e200)
        as_tiny = TP.AbsorbingSphere(1.0e-200)
        @test !TP.is_outside(SA[0.5e200, 0.0, 0.0], as_huge)
        @test TP.is_outside(SA[2.0e200, 0.0, 0.0], as_huge)
        @test !TP.is_outside(SA[0.5e-200, 0.0, 0.0], as_tiny)
        @test TP.is_outside(SA[2.0e-200, 0.0, 0.0], as_tiny)

        # Issue #11: GPUGridSlab clamped endpoints avoid inactive-snapshot NaN/cancellation
        B_big = [SA[1.0e16, 0.0, 0.0] for _ in x, _ in y, _ in z]
        B_one = [SA[1.0, 0.0, 0.0] for _ in x, _ in y, _ in z]
        B_nan = [SA[NaN, NaN, NaN] for _ in x, _ in y, _ in z]
        g_big = TP._to_gpu_grid(build_interpolator(B_big, x, y, z, 1, TP.ClampExtrap()), CPU())
        g_one = TP._to_gpu_grid(build_interpolator(B_one, x, y, z, 1, TP.ClampExtrap()), CPU())
        g_nan = TP._to_gpu_grid(build_interpolator(B_nan, x, y, z, 1, TP.ClampExtrap()), CPU())
        slab_cancel = TP.GPUGridSlab(g_big, g_one, 0.0, 1.0)
        @test slab_cancel(pt, 0.0) == SA[1.0e16, 0.0, 0.0]
        @test slab_cancel(pt, 1.0) == SA[1.0, 0.0, 0.0]
        v_end, J_end = TP.value_and_jacobian(slab_cancel, pt, 1.0)
        @test v_end == SA[1.0, 0.0, 0.0] && iszero(J_end)
        slab_nan1 = TP.GPUGridSlab(g_nan, g_one, 0.0, 1.0)
        slab_nan2 = TP.GPUGridSlab(g_one, g_nan, 0.0, 1.0)
        @test slab_nan1(pt, 1.0) == SA[1.0, 0.0, 0.0]
        @test slab_nan2(pt, 0.0) == SA[1.0, 0.0, 0.0]
        @test ForwardDiff.derivative(t -> slab_cancel(pt, t)[1], -0.5) == 0.0
        @test ForwardDiff.derivative(t -> slab_cancel(pt, t)[1], 1.5) == 0.0
        @test @inferred(slab_cancel(pt, 0.5)) == SA[0.5e16 + 0.5, 0.0, 0.0]
    end
end

end # module test_gpu_features
