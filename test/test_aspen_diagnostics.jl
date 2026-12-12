module test_aspen_diagnostics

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
import TestParticle.Adapt
using SciMLBase: ReturnCode
using LinearAlgebra: norm
using ..test_common: zero_E

struct _CustomAbsorbX <: TP.AbstractBoundary
    xmax::Float64
end
TP.is_outside(r, b::_CustomAbsorbX) = r[1] > b.xmax
TP.apply_boundary(r::SVector{3}, v::SVector{3}, b::_CustomAbsorbX) = (r, v, TP.is_outside(r, b))

struct _DummyChannel <: TP.AbstractMCCChannel end

@testset "ASPEN Diagnostics and Optical-Depth Stepping" begin
    @testset "isbits invariants and public docstrings" begin
        let
            @test isbitstype(TP.ExitFate)
            @test isbitstype(TP.ReactionKind)
            @test isbitstype(TP.NoRecorder)
            @test isbitstype(TP.CollisionEvent{Float64})
            @test isbitstype(TP.OpticalDepthBoris{Boris, Float64})
            od = TP.OpticalDepthBoris()
            @test od.alg == Boris()
            @test isbitstype(typeof(od))
            h = TP.RadialDepositionHistogram(10, 1.0, 3.0)
            @test Adapt.adapt(JLBackend(), h) isa TP.RadialDepositionHistogram{Float64, <:JLArray}

            docs_meta = Base.Docs.meta(TP)
            for sym in (
                    :ExitFate, :boundary_fate, :ReactionKind, :CollisionEvent,
                    :AbstractCollisionRecorder, :NoRecorder, :CollisionEventRecorder,
                    :RadialDepositionHistogram, :radial_bin, :radial_edges,
                    :radial_centers, :OpticalDepthBoris,
                )
                binding = Base.Docs.Binding(TP, sym)
                @test haskey(docs_meta, binding)
                doc_txt = join(first(values(docs_meta[binding].docs)).text, "\n")
                @test !isempty(strip(doc_txt))
            end

            @test TP.default_boris_alg() == Boris()
            @test_throws ArgumentError TP.default_boris_alg(:missing)
        end
    end

    @testset "ExitFate classification & E_min thermalization cutoff" begin
        let
            # boundary_fate across all boundary types
            @test TP.boundary_fate(SA[10.0, 0.0, 0.0], TP.OpenBoundary()) == TP.FATE_ACTIVE
            @test TP.boundary_fate(
                SA[10.0, 0.0, 0.0], TP.PeriodicBox((-1.0, -1.0, -1.0), (1.0, 1.0, 1.0))
            ) == TP.FATE_ACTIVE
            @test TP.boundary_fate(
                SA[10.0, 0.0, 0.0], TP.ReflectingBox((-1.0, -1.0, -1.0), (1.0, 1.0, 1.0))
            ) == TP.FATE_ACTIVE
            @test TP.boundary_fate(
                SA[2.0, 0.0, 0.0], TP.AbsorbingBox((-1.0, -1.0, -1.0), (1.0, 1.0, 1.0))
            ) == TP.FATE_OUTER_BOUNDARY
            @test TP.boundary_fate(SA[0.5, 0.0, 0.0], TP.AbsorbingSphere(1.0)) ==
                TP.FATE_ACTIVE
            @test TP.boundary_fate(SA[1.5, 0.0, 0.0], TP.AbsorbingSphere(1.0)) ==
                TP.FATE_OUTER_BOUNDARY

            sh = TP.AbsorbingShell(1.0, 3.0; center = SA[1.0, 0.0, 0.0])
            @test TP.boundary_fate(SA[1.5, 0.0, 0.0], sh) == TP.FATE_INNER_BOUNDARY
            @test TP.boundary_fate(SA[3.0, 0.0, 0.0], sh) == TP.FATE_ACTIVE
            @test TP.boundary_fate(SA[4.5, 0.0, 0.0], sh) == TP.FATE_OUTER_BOUNDARY

            # Single-particle solve with AbsorbingShell inner/outer and E_min thermalization
            p = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 0.0], q = 1.0, m = 1.0)
            sh0 = TP.AbsorbingShell(2.0, 5.0)
            fate_ref = Ref(TP.FATE_ACTIVE)
            sol_in = solve(
                TraceProblem(SA[2.5, 0.0, 0.0, -2.0, 0.0, 0.0], (0.0, 5.0), p), Boris();
                dt = 0.05, boundary = sh0, fate = fate_ref
            )
            @test sol_in.retcode == ReturnCode.Terminated && fate_ref[] == TP.FATE_INNER_BOUNDARY

            sol_out = solve(
                TraceProblem(SA[4.5, 0.0, 0.0, 2.0, 0.0, 0.0], (0.0, 5.0), p), Boris();
                dt = 0.05, boundary = sh0, fate = fate_ref
            )
            @test sol_out.retcode == ReturnCode.Terminated && fate_ref[] == TP.FATE_OUTER_BOUNDARY

            sol_ext = solve(
                TraceProblem(SA[1.0, 0.0, 0.0, 2.0, 0.0, 0.0], (0.0, 5.0), p), Boris();
                dt = 0.05, isoutside = (u, _, _) -> u[1] > 2.0, fate = fate_ref
            )
            @test sol_ext.retcode == ReturnCode.Terminated && fate_ref[] == TP.FATE_OUTSIDE

            # Thermalization cutoff via inelastic excitation/ionization in solve
            bg = TP.BackgroundNeutral(1.0e5, 50.0, 0.0; kB = 1.0)
            mcc_loss = TP.MCCCollision(
                bg, TP.ExcitationCollision(TP.ConstantCrossSection(1.0), 3.0)
            )
            sol_th = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 4.0, 0.0, 0.0], (0.0, 5.0), p), Boris();
                dt = 0.05, collisions = mcc_loss, E_min = 3.0, seed = 7, fate = fate_ref
            )
            @test sol_th.retcode == ReturnCode.Terminated
            @test fate_ref[] == TP.FATE_THERMALIZED
            @test 0.5 * sum(abs2, sol_th.u[end][4:6]) <= 3.0

            # E_min validation & error checks
            @test_throws ArgumentError solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 4.0, 0.0, 0.0], (0.0, 1.0), p), Boris();
                dt = 0.05, E_min = -1.0
            )
            @test_throws ArgumentError solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 4.0, 0.0, 0.0], (0.0, 1.0), (; q2m = 1.0, E = zero_E, B = (r, t) -> SA[0.0, 0.0, 0.0])),
                Boris(); dt = 0.05, E_min = 1.0
            )

            # Batch fates output (CPU & JLBackend bit-exact) including inner/outer/thermalized/active
            JLArrays.allowscalar(false)
            try
                xv = Float64[
                    2.05 0.0 0.0 -5.0 0.0 0.0
                    4.95 0.0 0.0 5.0 0.0 0.0
                    3.0 0.0 0.0 4.0 0.0 0.0
                    3.0 0.0 0.0 1.0 0.0 0.0
                ]
                out_cpu = similar(xv)
                fates_cpu = fill(TP.FATE_ACTIVE, 4)
                TP.trace_boris_collisional!(
                    out_cpu, xv, p, 0.05, 0.0, 10, mcc_loss, Boris();
                    boundary = TP.AbsorbingShell(2.0, 5.0), E_min = 2.0,
                    seed = 19, fates = fates_cpu, backend = CPU()
                )
                @test fates_cpu[1] == TP.FATE_INNER_BOUNDARY
                @test fates_cpu[2] == TP.FATE_OUTER_BOUNDARY
                @test fates_cpu[4] == TP.FATE_THERMALIZED

                out_jl = JLArray(zeros(size(xv)))
                fates_jl = JLArray(zeros(Int8, 4))
                TP.trace_boris_collisional!(
                    out_jl, JLArray(xv), p, 0.05, 0.0, 10, mcc_loss, Boris();
                    boundary = TP.AbsorbingShell(2.0, 5.0), E_min = 2.0,
                    seed = 19, fates = fates_jl, backend = JLBackend()
                )
                @test Array(out_jl) ≈ out_cpu rtol = 1.0e-12
                @test Array(fates_jl) == Int8.(fates_cpu)
                @test_throws DimensionMismatch TP.trace_boris_collisional!(
                    out_cpu, xv, p, 0.05, 0.0, 1, mcc_loss, Boris(); fates = Int8[0, 0]
                )
            finally
                JLArrays.allowscalar(true)
            end
        end
    end

    @testset "CollisionEventRecorder & RadialDepositionHistogram" begin
        let
            p = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 0.0], q = 1.0, m = 1.0)
            bg1 = TP.BackgroundNeutral(1.0e6, 20.0, 0.0; kB = 1.0)
            bg2 = TP.BackgroundNeutral(1.0e6, 10.0, 0.0; kB = 1.0)
            cs = TP.ConstantCrossSection(0.1)
            atm_Hp = TP.NeutralAtmosphere(
                TP.MCCCollision(
                    bg1,
                    TP.ElasticCollision(cs),
                    TP.IonizationCollision(cs, 1.0; secondary = TP.OpalSecondaryEnergy(2.0)),
                    TP.ElectronCaptureCollision(cs, 0.5),
                ),
                TP.MCCCollision(bg2, TP.ExcitationCollision(cs, 0.75));
                ν_max = 80.0,
            )
            atm_H0 = TP.NeutralAtmosphere(
                TP.MCCCollision(bg1, TP.ElectronStrippingCollision(cs, 0.25));
                ν_max = 40.0,
            )
            csc = TP.ChargeStateCollision(Int8(1) => atm_Hp, Int8(0) => atm_H0)

            # Single-particle event log in solve
            rec = TP.CollisionEventRecorder(Float64)
            @test isempty(rec) && length(rec) == 0
            sol = solve(
                TraceProblem(SA[1.5, 0.0, 0.0, 8.0, 0.0, 0.0], (0.0, 2.0), p), Boris();
                dt = 0.05, collisions = csc, seed = 42, recorder = rec
            )
            @test sol.retcode == ReturnCode.Success
            @test length(rec) > 0
            @test any(e -> e.kind == TP.REACTION_CAPTURE && e.state_after == Int8(0), rec.events)
            @test any(e -> e.kind == TP.REACTION_IONIZATION && e.species_idx == Int16(1), rec.events)
            @test any(e -> e.kind == TP.REACTION_EXCITATION && e.species_idx == Int16(2), rec.events)

            empty!(rec)
            @test isempty(rec)

            # max_events cap
            rec_cap = TP.CollisionEventRecorder(; max_events = 3)
            solve(
                TraceProblem(SA[1.5, 0.0, 0.0, 8.0, 0.0, 0.0], (0.0, 0.5), p), Boris();
                dt = 0.05, collisions = csc, seed = 42, recorder = rec_cap
            )
            @test length(rec_cap) <= 3

            # Batch CPU multithreaded recorder + RadialDepositionHistogram exact energy conservation
            n_p = 64
            xv = zeros(Float64, n_p, 6)
            xv[:, 1] .= 2.0
            xv[:, 4] .= 8.0
            out = similar(xv)
            counts = zeros(Int32, n_p)
            rec_batch = TP.CollisionEventRecorder(Float64)
            hist = TP.RadialDepositionHistogram(20, 0.0, 20.0)
            @test length(TP.radial_edges(hist)) == 21
            @test length(TP.radial_centers(hist)) == 20
            @test TP.radial_bin(hist, SA[25.0, 0.0, 0.0]) == Int32(0)

            TP.trace_boris_collisional!(
                out, xv, p, 0.05, 0.0, 10, csc, Boris();
                seed = 101, collision_counts = counts, recorder = rec_batch, backend = CPU()
            )
            @test length(rec_batch) == sum(counts)

            TP.trace_boris_collisional!(
                out, xv, p, 0.05, 0.0, 10, csc, Boris();
                seed = 101, recorder = hist, backend = CPU()
            )
            @test sum(hist.counts) == sum(counts)
            # Energy lost by particles in zero-E/B field matches sum(hist.energy_loss) & sum(event ΔE)
            E_lost_particles = sum(
                i -> 0.5 * (sum(abs2, xv[i, 4:6]) - sum(abs2, out[i, 4:6])), 1:n_p
            )
            @test sum(hist.energy_loss) ≈ E_lost_particles rtol = 1.0e-12
            @test sum(e -> e.ΔE, rec_batch.events) ≈ E_lost_particles rtol = 1.0e-12
            @test sum(hist.secondary_energy) ≈ sum(e -> e.E_sec, rec_batch.events) rtol = 1.0e-12
            @test sum(hist.ionization_counts) == count(e -> e.kind == TP.REACTION_IONIZATION, rec_batch.events)
            @test sum(hist.excitation_counts) == count(e -> e.kind == TP.REACTION_EXCITATION, rec_batch.events)
            @test sum(hist.capture_counts) == count(e -> e.kind == TP.REACTION_CAPTURE, rec_batch.events)
            @test sum(hist.stripping_counts) == count(e -> e.kind == TP.REACTION_STRIPPING, rec_batch.events)

            # GPU (JLBackend) RadialDepositionHistogram bit-exactness (both host-synced and pre-adapted)
            JLArrays.allowscalar(false)
            try
                hist_jl_host = TP.RadialDepositionHistogram(20, 0.0, 20.0)
                TP.trace_boris_collisional!(
                    JLArray(zeros(size(xv))), JLArray(xv), p, 0.05, 0.0, 10, csc, Boris();
                    seed = 101, recorder = hist_jl_host, backend = JLBackend()
                )
                @test hist_jl_host.counts == hist.counts
                @test hist_jl_host.energy_loss ≈ hist.energy_loss rtol = 1.0e-12
                @test hist_jl_host.secondary_energy ≈ hist.secondary_energy rtol = 1.0e-12

                hist_jl_dev = Adapt.adapt(JLBackend(), TP.RadialDepositionHistogram(20, 0.0, 20.0))
                TP.trace_boris_collisional!(
                    JLArray(zeros(size(xv))), JLArray(xv), p, 0.05, 0.0, 10, csc, Boris();
                    seed = 101, recorder = hist_jl_dev, backend = JLBackend()
                )
                @test Array(hist_jl_dev.counts) == hist.counts
                @test Array(hist_jl_dev.energy_loss) ≈ hist.energy_loss rtol = 1.0e-12

                @test_throws ArgumentError TP.trace_boris_collisional!(
                    JLArray(zeros(size(xv))), JLArray(xv), p, 0.05, 0.0, 1, csc, Boris();
                    recorder = TP.CollisionEventRecorder(), backend = JLBackend()
                )
            finally
                JLArrays.allowscalar(true)
            end

            empty!(hist)
            @test all(iszero, hist.counts) && all(iszero, hist.energy_loss)

            # Recorder constructor validation errors
            @test_throws ArgumentError TP.CollisionEventRecorder(; max_events = -1)
            @test_throws ArgumentError TP.RadialDepositionHistogram(0, 1.0, 2.0)
            @test_throws ArgumentError TP.RadialDepositionHistogram(4, -1.0, 2.0)
            @test_throws ArgumentError TP.RadialDepositionHistogram(4, 2.0, 2.0)
            @test_throws ArgumentError TP.RadialDepositionHistogram(4, 1.0, 2.0; center = (0.0, 0.0))
        end
    end

    @testset "OpticalDepthBoris adaptive stepping & exponential atmosphere" begin
        let
            # Constructor validation
            @test_throws ArgumentError TP.OpticalDepthBoris(; safety = 0.0)
            @test_throws ArgumentError TP.OpticalDepthBoris(; max_optical_depth = -0.1)
            @test_throws ArgumentError TP.OpticalDepthBoris(; dt_min = -1.0)
            @test_throws ArgumentError TP.OpticalDepthBoris(; dt_min = 0.2, dt_max = 0.1)
            @test_throws ArgumentError TP.OpticalDepthBoris(; max_substeps = 0)

            # Exponential stratified atmosphere n(r) = n0 * exp(-(r - r_min) / H) over [2.0, 6.0]
            # Spans exp(8) ≈ 2980× density variation; particle starts at r = 5.5 falling inward.
            r_min = 2.0
            r_max = 6.0
            H = 0.5
            n0 = 200.0
            n_exp(r, t) = n0 * exp(-(norm(r) - r_min) / H)
            bg_exp = TP.BackgroundNeutral(1.0e6, n_exp, 0.0; kB = 1.0)
            mcc_exp = TP.MCCCollision(
                bg_exp,
                TP.ExcitationCollision(
                    TP.ConstantCrossSection(0.05), 0.1; scattering = TP.ForwardScattering()
                ),
            )
            p_B = prepare(; E = zero_E, B = (r, t) -> SA[2.0, 0.0, 0.0], q = 1.0, m = 1.0)
            u0 = SA[5.5, 0.0, 0.0, -3.0, 0.5, 0.0]
            prob = TraceProblem(u0, (0.0, 1.15), p_B)

            # Collisionless gyro-only step adaptation check (saveat & E_min/maxiters)
            od_gyro = TP.OpticalDepthBoris(Boris(); safety = 0.05, max_optical_depth = 0.1)
            sol_g = solve(
                prob, od_gyro;
                collisions = TP.NoCollision(), saveat = [0.0, 0.5, 1.15],
                boundary = TP.AbsorbingShell(1.0, 10.0), seed = 1
            )
            @test sol_g.retcode == ReturnCode.Success
            @test sol_g.t == [0.0, 0.5, 1.15]
            @test sum(abs2, sol_g.u[end][4:6]) ≈ sum(abs2, u0[4:6]) rtol = 1.0e-12

            sol_max = solve(prob, od_gyro; maxiters = 2)
            @test sol_max.retcode == ReturnCode.MaxIters

            sol_isout = solve(
                prob, od_gyro; isoutside = (u, _, _) -> u[1] < 4.5, fate = Ref(TP.FATE_ACTIVE)
            )
            @test sol_isout.retcode == ReturnCode.Terminated

            # OpticalDepthBoris in exponential atmosphere deposits energy accurately across bins
            # while tightening dt in dense low altitude relative to thin upper altitude.
            rec_od = TP.RadialDepositionHistogram(8, r_min, r_max)
            fate_od = Ref(TP.FATE_ACTIVE)
            sol_od = solve(
                prob, od_gyro;
                collisions = mcc_exp,
                boundary = TP.AbsorbingShell(r_min, r_max),
                recorder = rec_od,
                fate = fate_od,
                seed = 77,
            )
            @test length(sol_od.t) > 5
            @test sum(rec_od.excitation_counts) > 0
            dts_od = diff(sol_od.t)
            # Steps in the thinner upper region (start) are larger than steps deep in the atmosphere
            @test maximum(dts_od[1:3]) > minimum(dts_od)
            @test dts_od[1] > dts_od[end - 1]

            # Charge-state rate estimator: neutral state == 0 skips gyro-frequency bound
            csc_neut = TP.ChargeStateCollision(
                Int8(1) => mcc_exp,
                Int8(0) => TP.MCCCollision(
                    TP.BackgroundNeutral(1.0e6, 0.0, 0.0; kB = 1.0),
                    TP.ElasticCollision(TP.ConstantCrossSection(0.05)),
                ),
            )
            fields0 = BorisPushers._node_fields(p_B, SA[5.5, 0.0, 0.0], 0.0)
            dt_q1 = Base.get_extension(TP, :TestParticleBorisPushersExt)._optical_depth_dt(
                SA[5.5, 0.0, 0.0], SA[-3.0, 0.0, 0.0], fields0, p_B, 0.0,
                csc_neut, Int8(1), Val(true), TP.OpticalDepthBoris(dt_max = 2.0), 2.0
            )
            dt_q0 = Base.get_extension(TP, :TestParticleBorisPushersExt)._optical_depth_dt(
                SA[5.5, 0.0, 0.0], SA[-3.0, 0.0, 0.0], fields0, p_B, 0.0,
                csc_neut, Int8(0), Val(true), TP.OpticalDepthBoris(dt_max = 2.0), 2.0
            )
            @test dt_q0 == 2.0 && dt_q1 < dt_q0

            # Rate estimator coverage on Langevin, Coulomb, Composite
            lang = TP.LangevinCollision(12.0, 100.0; kB = 1.0)
            coul = TP.CoulombCollision(
                TP.BackgroundPlasma(; q = 1.0, m = 1.0, n = 0.5, T = 0.1, kB = 1.0, eps0 = 1.0)
            )
            comp = TP.CompositeCollision(lang, coul, mcc_exp)
            @test TP._estimate_collision_rate(SA[3.0, 0.0, 0.0], SA[5.5, 0.0, 0.0], 0.0, p_B, comp, Int8(1)) > 12.0
            @test TP._estimate_collision_rate(SA[3.0, 0.0, 0.0], SA[5.5, 0.0, 0.0], 0.0, p_B, csc_neut, Int8(9)) == 0.0

            # Batch CPU & JLBackend bit-exactness with OpticalDepthBoris + RadialDepositionHistogram + Float32
            JLArrays.allowscalar(false)
            try
                xv = Float64[
                    5.5 0.0 0.0 -3.0 0.0 0.5
                    5.2 0.3 0.0 -2.5 -0.4 0.3
                    4.8 -0.2 0.1 -2.0 0.5 -0.2
                    3.0 0.0 0.0 -4.0 0.0 0.0
                ]
                out_cpu = similar(xv)
                c_cpu = zeros(Int32, 4)
                f_cpu = fill(TP.FATE_ACTIVE, 4)
                h_cpu = TP.RadialDepositionHistogram(8, r_min, r_max)
                od_batch = TP.OpticalDepthBoris(Boris(); safety = 0.05, max_optical_depth = 0.1, max_substeps = 32)
                TP.trace_boris_collisional!(
                    out_cpu, xv, p_B, 0.5, 0.0, 3, csc_neut, od_batch;
                    boundary = TP.AbsorbingShell(r_min, r_max), E_min = 0.2,
                    seed = 202, collision_counts = c_cpu,
                    states_in = Int8[1, 0, 1, 1], fates = f_cpu, recorder = h_cpu, backend = CPU()
                )

                out_jl = JLArray(zeros(size(xv)))
                c_jl = JLArray(zeros(Int32, 4))
                f_jl = JLArray(zeros(Int8, 4))
                h_jl = TP.RadialDepositionHistogram(8, r_min, r_max)
                TP.trace_boris_collisional!(
                    out_jl, JLArray(xv), p_B, 0.5, 0.0, 3, csc_neut, od_batch;
                    boundary = TP.AbsorbingShell(r_min, r_max), E_min = 0.2,
                    seed = 202, collision_counts = c_jl,
                    states_in = Int8[1, 0, 1, 1], fates = f_jl, recorder = h_jl,
                    backend = JLBackend()
                )
                @test Array(out_jl) ≈ out_cpu rtol = 1.0e-12
                @test Array(c_jl) == c_cpu
                @test Array(f_jl) == Int8.(f_cpu)
                @test h_jl.counts == h_cpu.counts
                @test h_jl.energy_loss ≈ h_cpu.energy_loss rtol = 1.0e-12

                # Float32 SI Proton run with OpticalDepthBoris + RadialDepositionHistogram(T = Float32)
                p32 = prepare(; E = zero_E, B = (r, t) -> SA[0.0f0, 0.0f0, 1.0f-7], species = Proton)
                bg32 = TP.BackgroundNeutral(44.0f0 * Float32(Proton.m), 1.0f18, 200.0f0)
                mcc32 = TP.MCCCollision(bg32, TP.ElasticCollision(TP.ConstantCrossSection(1.0f-19)))
                xv32 = Float32[2.0f6 0.0f0 0.0f0 -4.0f5 0.0f0 0.0f0]
                h32 = TP.RadialDepositionHistogram(4, 1.0f6, 3.0f6; T = Float32)
                out32_jl = JLArray(zeros(Float32, 1, 6))
                TP.trace_boris_collisional!(
                    out32_jl, JLArray(xv32), p32, 1.0f-2, 0.0f0, 5, mcc32,
                    TP.OpticalDepthBoris(Boris(); safety = 0.05f0, max_optical_depth = 0.1f0, max_substeps = 16);
                    seed = 3, recorder = h32
                )
                @test all(isfinite, Array(out32_jl))
            finally
                JLArrays.allowscalar(true)
            end
        end
    end

    @testset "Review fixes & additional coverage" begin
        let
            ext = Base.get_extension(TP, :TestParticleBorisPushersExt)
            p = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 0.0], q = 1.0, m = 1.0)

            # 1. _AtomicRadialDepositionRecorder Adapt, record across all reaction kinds, sync back
            h_at = TP.RadialDepositionHistogram(4, 0.0, 4.0)
            ar = ext._AtomicRadialDepositionRecorder(h_at)
            ar_jl = Adapt.adapt(JLBackend(), ar)
            @test ar_jl isa ext._AtomicRadialDepositionRecorder{<:TP.RadialDepositionHistogram{Float64, <:JLArray}}
            @test !ext._supports_ka_atomic(CPU())
            for kind in (
                    TP.REACTION_ELASTIC, TP.REACTION_IONIZATION, TP.REACTION_EXCITATION,
                    TP.REACTION_CAPTURE, TP.REACTION_STRIPPING,
                )
                TP._record_event!(
                    ar, 0.0, SA[1.5, 0.0, 0.0], SA[2.0, 0.0, 0.0], SA[1.0, 0.0, 0.0],
                    1.0, 0.25, kind, Int16(1), Int16(1), Int8(1), Int8(1)
                )
            end
            # Out-of-range bin is safely ignored
            TP._record_event!(
                ar, 0.0, SA[10.0, 0.0, 0.0], SA[2.0, 0.0, 0.0], SA[1.0, 0.0, 0.0],
                1.0, 0.0, TP.REACTION_IONIZATION, Int16(1), Int16(1), Int8(1), Int8(1)
            )
            h_host = TP.RadialDepositionHistogram(4, 0.0, 4.0)
            ext._sync_recorder_from_backend!(h_host, ar)
            @test h_host.counts[2] == 5 &&
                h_host.ionization_counts[2] == 1 &&
                h_host.excitation_counts[2] == 1 &&
                h_host.capture_counts[2] == 1 &&
                h_host.stripping_counts[2] == 1

            # 2. Thermalized endpoint saving across Boris (main, remainder, save_end=false) & OpticalDepthBoris
            bg_hi = TP.BackgroundNeutral(1.0e5, 50.0, 0.0; kB = 1.0)
            mcc_hi = TP.MCCCollision(bg_hi, TP.ExcitationCollision(TP.ConstantCrossSection(1.0), 3.0))
            rec_th = TP.RadialDepositionHistogram(8, 0.0, 50.0)
            fate_th = Ref(TP.FATE_ACTIVE)
            sol_th_end = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 4.0, 0.0, 0.0], (0.0, 5.0), p), Boris();
                dt = 0.05, collisions = mcc_hi, E_min = 3.0, seed = 7,
                save_everystep = false, save_end = true, recorder = rec_th, fate = fate_th
            )
            E0_th = 0.5 * 4.0^2
            E_end_th = 0.5 * sum(abs2, sol_th_end.u[end][4:6])
            @test fate_th[] == TP.FATE_THERMALIZED && E_end_th <= 3.0
            @test E0_th - E_end_th ≈ sum(rec_th.energy_loss) rtol = 1.0e-12

            sol_th_noend = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 4.0, 0.0, 0.0], (0.0, 5.0), p), Boris();
                dt = 0.05, collisions = mcc_hi, E_min = 3.0, seed = 7,
                save_everystep = false, save_end = false, fate = fate_th
            )
            @test length(sol_th_noend.u) == 1

            # Remainder branch thermalization (n_full = 0, dt_rem = 0.03)
            sol_th_rem = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 3.0, 0.0, 0.0], (0.0, 0.03), p), Boris();
                dt = 0.1, collisions = mcc_hi, E_min = 3.0, seed = 2, fate = fate_th
            )
            @test fate_th[] == TP.FATE_THERMALIZED && 0.5 * sum(abs2, sol_th_rem.u[end][4:6]) <= 3.0

            # OpticalDepthBoris thermalization & initial_state = 0 + save_everystep = false
            rec_od_th = TP.RadialDepositionHistogram(8, 0.0, 50.0)
            sol_od_th = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 4.0, 0.0, 0.0], (0.0, 5.0), p),
                TP.OpticalDepthBoris(Boris(); safety = 0.05, max_optical_depth = 0.1);
                collisions = mcc_hi, E_min = 3.0, seed = 7, initial_state = 0,
                save_everystep = false, recorder = rec_od_th, fate = fate_th
            )
            @test fate_th[] == TP.FATE_THERMALIZED
            @test E0_th - 0.5 * sum(abs2, sol_od_th.u[end][4:6]) ≈ sum(rec_od_th.energy_loss) rtol = 1.0e-12

            # 3. Large absolute time origin tspan = (1e15, 1e15 + 1.0) in OpticalDepthBoris
            sol_bigt = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 2.0, 0.0, 0.0], (1.0e15, 1.0e15 + 1.0), p),
                TP.OpticalDepthBoris(Boris(); dt_max = 0.25)
            )
            @test sol_bigt.retcode == ReturnCode.Success
            @test sol_bigt.t[end] == 1.0e15 + 1.0
            @test sol_bigt.u[end][1] ≈ 2.0 rtol = 1.0e-6

            # 4. Unsupported custom RHS / validation guards in solve(..., OpticalDepthBoris)
            prob_custom = TraceProblem(
                (u, p, t) -> u, SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p
            )
            @test_throws ArgumentError solve(prob_custom, TP.OpticalDepthBoris())
            @test_throws ArgumentError solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p),
                TP.OpticalDepthBoris(Boris()); callback = DiscreteCallback((u, t, i) -> false, i -> nothing)
            )
            @test_throws ArgumentError solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p),
                TP.OpticalDepthBoris(Boris()); maxiters = 0
            )
            @test_throws ArgumentError solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (1.0, 0.0), p),
                TP.OpticalDepthBoris(Boris())
            )
            @test_throws ArgumentError solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p),
                TP.OpticalDepthBoris(:not_boris)
            )
            @test_throws ArgumentError solve(
                TraceProblem{RelativisticOrbit}(
                    SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), (; p..., c = 10.0)
                ),
                TP.OpticalDepthBoris(Boris())
            )

            # 5. Substep budget exhaustion returns FATE_MAX_SUBSTEPS without unbounded final step
            od_cap = TP.OpticalDepthBoris(Boris(); dt_max = 0.01, max_substeps = 2)
            xv_cap = Float64[0.0 0.0 0.0 2.0 0.0 0.0]
            out_cap = similar(xv_cap)
            fates_cap = [TP.FATE_ACTIVE]
            TP.trace_boris_collisional!(
                out_cap, xv_cap, p, 1.0, 0.0, 1, TP.NoCollision(), od_cap;
                fates = fates_cap, backend = CPU()
            )
            @test fates_cap[1] == TP.FATE_MAX_SUBSTEPS && isapprox(out_cap[1, 1], 0.04; rtol = 1.0e-12)
            JLArrays.allowscalar(false)
            try
                out_cap_jl = JLArray(zeros(1, 6))
                fates_cap_jl = JLArray([Int8(0)])
                TP.trace_boris_collisional!(
                    out_cap_jl, JLArray(xv_cap), p, 1.0, 0.0, 1, TP.NoCollision(), od_cap;
                    fates = fates_cap_jl, backend = JLBackend()
                )
                @test Array(fates_cap_jl)[1] == Int8(TP.FATE_MAX_SUBSTEPS)
                @test Array(out_cap_jl)[1, 1] ≈ 0.04 rtol = 1.0e-12
            finally
                JLArrays.allowscalar(true)
            end

            # 6. Negative dt rejected for OpticalDepthBoris even with NoCollision()
            @test_throws ArgumentError solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p),
                TP.OpticalDepthBoris(Boris()); dt = -0.1
            )
            @test_throws ArgumentError TP.trace_boris_collisional!(
                out_cap, xv_cap, p, -0.1, 0.0, 1, TP.NoCollision(), od_cap
            )
            @test_throws ArgumentError TP.trace_boris_collisional!(
                out_cap, xv_cap, p, 0.1, 0.0, 1, TP.NoCollision(), od_cap; E_min = -1.0
            )

            # 7. RadialDepositionHistogram(T = Float32) keeps Float32 storage even with Float64 defaults
            h32_def = TP.RadialDepositionHistogram(8, 1.0, 3.0; T = Float32)
            @test eltype(h32_def.energy_loss) === Float32
            @test eltype(h32_def.secondary_energy) === Float32
            @test h32_def.center isa SVector{3, Float32}

            # 8. Custom AbstractBoundary fallback compatibility
            cbnd = _CustomAbsorbX(1.5)
            @test TP.boundary_fate(SA[1.0, 0.0, 0.0], cbnd) == TP.FATE_ACTIVE
            @test TP.boundary_fate(SA[2.0, 0.0, 0.0], cbnd) == TP.FATE_OUTER_BOUNDARY
            @test TP._apply_boundary_fate(SA[2.0, 0.0, 0.0], SA[1.0, 0.0, 0.0], cbnd)[3] ==
                TP.FATE_OUTER_BOUNDARY
            sol_cb = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 2.0, 0.0, 0.0], (0.0, 5.0), p), Boris();
                dt = 0.1, boundary = cbnd, fate = fate_th
            )
            @test sol_cb.retcode == ReturnCode.Terminated && fate_th[] == TP.FATE_OUTER_BOUNDARY

            # 9. Additional branch coverage on NoRecorder, REACTION_OTHER, ChargeExchange, Coulomb n_b==0/state==0
            nr = TP.NoRecorder()
            @test TP._record_event!(
                nr, 0.0, SA[0.0, 0.0, 0.0], SA[1.0, 0.0, 0.0], SA[1.0, 0.0, 0.0],
                0.0, 0.0, TP.REACTION_OTHER, Int16(1), Int16(1), Int8(1), Int8(1)
            ) === nothing
            @test TP._make_local_recorder(nr) === nr
            @test TP._merge_recorder!(nr, nr) === nr
            @test TP._reaction_kind(_DummyChannel()) == TP.REACTION_OTHER

            mcc_cx = TP.MCCCollision(bg_hi, TP.ChargeExchangeCollision(TP.ConstantCrossSection(1.0)))
            rec_cx = TP.CollisionEventRecorder(Float64)
            solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 4.0, 0.0, 0.0], (0.0, 0.5), p), Boris();
                dt = 0.05, collisions = mcc_cx, recorder = rec_cx, seed = 5
            )
            @test any(e -> e.kind == TP.REACTION_CHARGE_EXCHANGE, rec_cx.events)

            coul_empty = TP.CoulombCollision(
                TP.BackgroundPlasma(; q = 1.0, m = 1.0, n = 0.0, T = 0.1, kB = 1.0, eps0 = 1.0)
            )
            coul_full = TP.CoulombCollision(
                TP.BackgroundPlasma(; q = 1.0, m = 1.0, n = 1.0, T = 0.1, kB = 1.0, eps0 = 1.0)
            )
            @test TP._estimate_collision_rate(SA[2.0, 0.0, 0.0], SA[0.0, 0.0, 0.0], 0.0, p, coul_full, Int8(0)) == 0.0
            @test TP._estimate_collision_rate(SA[2.0, 0.0, 0.0], SA[0.0, 0.0, 0.0], 0.0, p, coul_empty, Int8(1)) == 0.0

            # Round 2 fixes:
            # 10. Diagnostics-only solve preserves ordinary collisionless Boris trajectory + AdaptiveBoris
            p_B = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 1.0], q = 1.0, m = 1.0)
            prob_B = TraceProblem(SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p_B)
            sol_plain = solve(prob_B, Boris(); dt = 0.2)
            fate_diag = Ref(TP.FATE_OUTSIDE)
            rec_diag = TP.CollisionEventRecorder(Float64)
            sol_diag = solve(prob_B, Boris(); dt = 0.2, recorder = rec_diag, fate = fate_diag)
            @test sol_diag.u == sol_plain.u && fate_diag[] == TP.FATE_ACTIVE
            sol_diag_out = solve(
                prob_B, Boris(); dt = 0.2, isoutside = (u, _, _) -> u[1] > 0.3, fate = fate_diag
            )
            @test sol_diag_out.retcode == ReturnCode.Terminated && fate_diag[] == TP.FATE_OUTSIDE
            sol_adapt = solve(prob_B, AdaptiveBoris(safety = 0.05); fate = fate_diag)
            @test sol_adapt.retcode == ReturnCode.Success && fate_diag[] == TP.FATE_ACTIVE

            # 11. Relative-time stepping at large t0 + DtLessThanMin / FATE_MAX_SUBSTEPS on unrepresentable dt
            sol_1e15 = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 2.0, 0.0, 0.0], (1.0e15, 1.0e15 + 1.0), p),
                OpticalDepthBoris(Boris(); dt_max = 0.01)
            )
            @test sol_1e15.retcode == ReturnCode.Success && length(sol_1e15.t) >= 100
            @test sol_1e15.u[end][1] ≈ 2.0 rtol = 1.0e-12

            p_stall = prepare(;
                E = zero_E, B = (r, t) -> r[1] > 0.2 ? SA[0.0, 0.0, 1.0e20] : SA[0.0, 0.0, 1.0],
                q = 1.0, m = 1.0
            )
            sol_stall = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 2.0, 0.0, 0.0], (0.0, 1.0), p_stall),
                OpticalDepthBoris(Boris())
            )
            @test sol_stall.retcode == ReturnCode.DtLessThanMin

            xv_bigt = Float64[0.0 0.0 0.0 2.0 0.0 0.0]
            out_bigt = similar(xv_bigt)
            fates_bigt = [TP.FATE_ACTIVE]
            TP.trace_boris_collisional!(
                out_bigt, xv_bigt, p, 1.0, 1.0e15, 1, TP.NoCollision(),
                OpticalDepthBoris(Boris(); dt_max = 0.01, max_substeps = 200);
                fates = fates_bigt, backend = CPU()
            )
            @test fates_bigt[1] == TP.FATE_ACTIVE && isapprox(out_bigt[1, 1], 2.0; rtol = 1.0e-12)
            JLArrays.allowscalar(false)
            try
                out_bigt_jl = JLArray(zeros(1, 6))
                fates_bigt_jl = JLArray([Int8(0)])
                TP.trace_boris_collisional!(
                    out_bigt_jl, JLArray(xv_bigt), p, 1.0, 1.0e15, 1, TP.NoCollision(),
                    OpticalDepthBoris(Boris(); dt_max = 0.01, max_substeps = 2);
                    fates = fates_bigt_jl, backend = JLBackend()
                )
                @test Array(fates_bigt_jl)[1] == Int8(TP.FATE_MAX_SUBSTEPS)
                @test Array(out_bigt_jl)[1, 1] ≈ 0.04 rtol = 1.0e-12
            finally
                JLArrays.allowscalar(true)
            end

            # 12. Converted histogram bounds validation in T = Float32
            @test_throws ArgumentError TP.RadialDepositionHistogram(4, 16777216.0, 16777217.0; T = Float32)
            @test_throws ArgumentError TP.RadialDepositionHistogram(4, 0.0, Inf)
            @test_throws ArgumentError TP.RadialDepositionHistogram(4, 0.0, 1.0; center = SA[Inf, 0.0, 0.0])

            # 13. Initially sub-threshold E_min particle terminates immediately before acceleration
            p_acc = prepare(;
                E = (r, t) -> SA[10.0, 0.0, 0.0], B = (r, t) -> SA[0.0, 0.0, 0.0], q = 1.0, m = 1.0
            )
            fate_init = Ref(TP.FATE_ACTIVE)
            sol_init0 = solve(
                TraceProblem(SA[1.0, 0.0, 0.0, 0.0, 0.0, 0.0], (0.0, 2.0), p_acc), Boris();
                dt = 0.5, E_min = 1.0, fate = fate_init
            )
            @test sol_init0.retcode == ReturnCode.Terminated && fate_init[] == TP.FATE_THERMALIZED
            @test sol_init0.u[end] == SA[1.0, 0.0, 0.0, 0.0, 0.0, 0.0]

            sol_init_od = solve(
                TraceProblem(SA[1.0, 0.0, 0.0, 0.0, 0.0, 0.0], (0.0, 2.0), p_acc),
                OpticalDepthBoris(Boris()); E_min = 1.0, fate = fate_init
            )
            @test sol_init_od.retcode == ReturnCode.Terminated && fate_init[] == TP.FATE_THERMALIZED
            @test sol_init_od.u[end] == SA[1.0, 0.0, 0.0, 0.0, 0.0, 0.0]

            xv_zero = Float64[1.0 0.0 0.0 0.0 0.0 0.0]
            out_zero = similar(xv_zero)
            fates_zero = [TP.FATE_ACTIVE]
            TP.trace_boris_collisional!(
                out_zero, xv_zero, p_acc, 2.0, 0.0, 1, TP.NoCollision(), Boris();
                E_min = 1.0, fates = fates_zero, backend = CPU()
            )
            @test fates_zero[1] == TP.FATE_THERMALIZED && out_zero == xv_zero

            # 14. Thermalized + isoutside simultaneously reports FATE_OUTSIDE
            sol_th_out = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 3.0, 0.0, 0.0], (0.0, 0.5), p), Boris();
                dt = 0.05, collisions = mcc_hi, E_min = 3.0, seed = 7,
                isoutside = (u, _, _) -> true, fate = fate_init
            )
            @test sol_th_out.retcode == ReturnCode.Terminated && fate_init[] == TP.FATE_OUTSIDE
        end
    end

    @testset "Collisionless solve inference check" begin
        let
            p = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 1.0], q = 1.0, m = 1.0)
            prob = TraceProblem(SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p)
            sol = @inferred solve(prob, Boris(); dt = 0.05)
            @test sol.retcode == ReturnCode.Success
        end
    end
end

end # module test_aspen_diagnostics
