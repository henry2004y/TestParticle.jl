module test_exosphere_ext

if !isdefined(Main, :test_common)
    Base.include(Main, joinpath(@__DIR__, "test_common.jl"))
end

using Test
using TestParticle
import TestParticle as TP
using BorisPushers
using Exosphere
import Exosphere as Exo
using StaticArrays
using KernelAbstractions
using JLArrays
JLArrays.allowscalar(false)
import TestParticle.Adapt
using SciMLBase: ReturnCode
using LinearAlgebra: norm, dot, normalize
using Statistics: mean, var
using ..test_common: zero_E

@testset "Exosphere.jl Extension & Photoionization Bridge" begin
    @testset "SpeedCrossSection adapter" begin
        let
            # Equal mass (H+ + H): μ = m_p / 2, so E_cm = 0.25 * m_p * g^2
            m_p = Proton.m
            m_H = Exo.NeutralSpecies("H").m
            fit_equal(g) = 2.0e-20 * (g / 1.0e5)^(-0.5)
            cs_eq = TP.SpeedCrossSection(fit_equal, m_p, m_p)
            @test isbitstype(typeof(cs_eq))
            @test Adapt.adapt(CPU(), cs_eq) === cs_eq
            g_test = 3.5e5
            E_cm_eq = 0.5 * (0.5 * m_p) * g_test^2
            @test cs_eq(E_cm_eq) ≈ fit_equal(g_test) rtol = 1.0e-12
            @test cs_eq(-1.0) == 0.0

            # Unequal mass (H+ + O): μ = m_p * m_O / (m_p + m_O)
            m_O = Exo.NeutralSpecies("O").m
            cs_un = TP.SpeedCrossSection(fit_equal, m_p, m_O)
            μ_un = m_p * m_O / (m_p + m_O)
            E_cm_un = 0.5 * μ_un * g_test^2
            @test cs_un(E_cm_un) ≈ fit_equal(g_test) rtol = 1.0e-12
            # Verify factor-of-2 distinction vs naive lab-energy formula
            @test !isapprox(cs_eq(0.5 * m_p * g_test^2), fit_equal(g_test); rtol = 0.05)

            # Explicit reduced mass constructor & Float32
            cs_mu = TP.SpeedCrossSection(g -> Float32(g) * 1.0f-25; μ = Float32(μ_un))
            @test isbitstype(typeof(cs_mu))
            @test cs_mu(Float32(E_cm_un)) ≈ Float32(g_test) * 1.0f-25 rtol = 1.0f-5

            # Clamp negative outputs to zero
            cs_neg = TP.SpeedCrossSection(g -> g - 10.0; μ = 1.0)
            @test cs_neg(2.0) == 0.0

            # Validation
            @test_throws ArgumentError TP.SpeedCrossSection(fit_equal, -1.0, m_H)
            @test_throws ArgumentError TP.SpeedCrossSection(fit_equal, m_p, 0.0)
            @test_throws ArgumentError TP.SpeedCrossSection(fit_equal; μ = 0.0)
            @test_throws ArgumentError TP.SpeedCrossSection(fit_equal; μ = Inf)
        end
    end

    @testset "SpontaneousTransition & PhotoionizationTransition" begin
        let
            # Direct and ν_max survival fraction exp(-ν t)
            p = prepare(; B = (r, t) -> SA[0.0, 0.0, 1.0e-7], species = Proton)
            ν0 = 0.4
            t_end = 1.5
            N = 4000
            xv_in = zeros(Float64, N, 6)
            xv_in[:, 4] .= 1.0e3

            for pt in (
                    TP.PhotoionizationTransition(ν0),
                    TP.PhotoionizationTransition(ν0; ν_max = 1.0),
                    TP.PhotoionizationTransition(ν0, (r, t) -> r[1] >= 0.0 ? 1.0 : 0.0),
                )
                @test isbitstype(typeof(pt))
                xv_out = similar(xv_in)
                st_in = fill(Int8(0), N)
                st_out = fill(Int8(-1), N)
                counts = zeros(Int32, N)
                TP.trace_boris_collisional!(
                    xv_out, xv_in, p, 0.05, 0.0, round(Int, t_end / 0.05), pt, Boris();
                    seed = 101, states_in = st_in, states_out = st_out,
                    collision_counts = counts,
                )
                frac_neutral = count(==(Int8(0)), st_out) / N
                @test isapprox(frac_neutral, exp(-ν0 * t_end); atol = 0.025)
                @test all(i -> st_out[i] == Int8(1) ? counts[i] == 1 : counts[i] == 0, 1:N)
                # Velocity preserved on photoionization
                @test all(i -> xv_out[i, 4:6] == [1.0e3, 0.0, 0.0] || st_out[i] == Int8(1), 1:N)
            end

            # No-op when particle is already in new_state
            xv_s1 = similar(xv_in)
            st_already = fill(Int8(1), N)
            st_out1 = fill(Int8(-1), N)
            counts1 = zeros(Int32, N)
            TP.trace_boris_collisional!(
                xv_s1, xv_in, p, 0.05, 0.0, 20, TP.PhotoionizationTransition(5.0), Boris();
                seed = 7, states_in = st_already, states_out = st_out1,
                collision_counts = counts1,
            )
            @test all(==(Int8(1)), st_out1)
            @test all(==(Int32(0)), counts1)

            # CollisionEventRecorder captures REACTION_PHOTOIONIZATION with ΔE == 0 and 0 -> 1
            rec = TP.CollisionEventRecorder(Float64)
            prob = TraceProblem(SA[0.0, 0.0, 0.0, 1.0e4, 0.0, 0.0], (0.0, 2.0), p)
            sol = solve(
                prob, Boris();
                dt = 0.05,
                collisions = TP.PhotoionizationTransition(2.0),
                initial_state = Int8(0),
                seed = 5,
                recorder = rec,
            )
            @test sol.retcode == ReturnCode.Success
            @test length(rec.events) == 1
            ev = rec.events[1]
            @test ev.kind == TP.REACTION_PHOTOIONIZATION
            @test ev.state_before == Int8(0)
            @test ev.state_after == Int8(1)
            @test ev.ΔE == 0.0
            @test ev.v_before == ev.v_after

            # Mid-step handoff inside ChargeStateCollision & OpticalDepthBoris
            p_cyc = prepare(; B = (r, t) -> SA[0.0, 0.0, 1.0e-3], species = Proton)
            T_g = TP.get_gyroperiod(1.0e-3; species = Proton)
            bg_i = TP.BackgroundNeutral(Proton.m, 1.0e18, 0.0)
            mcc_i = TP.MCCCollision(
                bg_i, TP.ElasticCollision(TP.ConstantCrossSection(1.0e-19))
            )
            csc = TP.ChargeStateCollision(
                Int8(0) => TP.PhotoionizationTransition(1.0 / (2.0 * T_g); ν_max = 1.0 / T_g),
                Int8(1) => mcc_i,
            )
            alg_od = OpticalDepthBoris(Boris(); safety = 0.05, max_optical_depth = 0.1, dt_max = T_g)
            sol_od = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 1.0e5, 0.0, 0.0], (0.0, 15.0 * T_g), p_cyc),
                alg_od;
                collisions = csc,
                initial_state = Int8(0),
                seed = 42,
            )
            @test sol_od.retcode == ReturnCode.Success
            # First step as neutral uses dt_coll / dt_max (> gyro step 0.05*T_g)
            @test (sol_od.t[2] - sol_od.t[1]) > 0.1 * T_g

            # Validation errors
            @test_throws ArgumentError TP.SpontaneousTransition(-1.0)
            @test_throws ArgumentError TP.SpontaneousTransition(1.0; ν_max = 0.0)
            @test_throws ArgumentError TP.PhotoionizationTransition(-0.1)
            @test_throws ArgumentError TP.PhotoionizationTransition(Inf)
            @test_throws ArgumentError TP.PhotoionizationTransition(1.0, (r, t) -> 1.0; ν_max = -1.0)
        end
    end

    @testset "ExosphereBackground & NeutralAtmosphere integration" begin
        let
            # Tuple-backed ExosphereModel (Mars-like O + H, SI units)
            sp_O = Exo.NeutralSpecies("O")
            sp_H = Exo.NeutralSpecies("H")
            Rm = 3.39e6
            pop_O = Exo.NeutralPopulation(
                sp_O,
                Exo.DayNightProfile(
                    Exo.ExponentialProfile(1.0e14, Rm, 50.0e3);
                    asymmetry = 0.5, min_factor = 0.2,
                );
                velocity = Exo.CorotationVelocity((0.0, 0.0, 7.088e-5)),
                temperature = Exo.ConstantTemperature(200.0),
            )
            pop_H = Exo.NeutralPopulation(
                sp_H,
                Exo.ChamberlainProfile(1.0e11, Rm, 2.0e6);
                temperature = Exo.ConstantTemperature(250.0),
            )
            od = Exo.OpticalDepth(; cross_sections = (1.0e-21, 6.0e-22), chapman = true)
            exo = Exo.ExosphereModel(pop_O, pop_H; planet_radius = Rm, optical_depth = od)

            bg_O = TP.ExosphereBackground(exo; species = 1)
            bg_H = TP.BackgroundNeutral(exo; species = 2)
            bg_pop = TP.ExosphereBackground(pop_O)
            @test isbitstype(typeof(bg_O))
            @test isbitstype(typeof(bg_H))
            @test isbitstype(typeof(bg_pop))
            @test TP._neutral_mass(bg_O, Float64) == sp_O.m
            @test TP._neutral_mass(bg_H, Float64) == sp_H.m
            @test TP._neutral_mass(bg_pop, Float64) == sp_O.m

            r_day = SA[Rm + 100.0e3, 0.0, 0.0]
            loc_O = TP._neutral_local_state(bg_O, r_day, 0.0)
            st_O = Exo.neutral_state(exo, r_day; species = 1, kB = TP.KB_SI)
            @test loc_O.n ≈ st_O.n
            @test loc_O.u ≈ st_O.u
            @test loc_O.T ≈ st_O.T

            # UnitScale (kB = 1.0)
            scale = Exo.UnitScale(; length = Rm, density = 1.0e12, velocity = 1.0e5, mass = Proton.m)
            sp_code = Exo.NeutralSpecies(scale, "H")
            pop_code = Exo.NeutralPopulation(
                sp_code,
                Exo.ExponentialProfile(100.0, 1.0, 0.2);
                temperature = Exo.ConstantTemperature(0.01),
            )
            exo_code = Exo.ExosphereModel(pop_code; planet_radius = 1.0)
            bg_code = TP.ExosphereBackground(exo_code, scale; species = 1)
            @test bg_code.kB == 1.0
            @test TP.BackgroundNeutral(pop_code, scale).kB == 1.0

            # GriddedNeutralField (Cartesian & Spherical)
            grid_c = Exo.CartesianNeutralGrid((-2.0, -2.0, -2.0), (0.5, 0.5, 0.5), (9, 9, 9))
            field_c = Exo.GriddedNeutralField(grid_c, 1; masses = (1.0,), planet_radius = 0.5)
            Exo.sample_to_grid!(field_c, exo_code)
            bg_gc = TP.ExosphereBackground(field_c, scale; species = 1)
            loc_gc = TP._neutral_local_state(bg_gc, SA[1.25, 0.25, -0.25], 0.0)
            st_gc = Exo.neutral_state(field_c, SA[1.25, 0.25, -0.25]; species = 1, kB = 1.0)
            @test loc_gc.n ≈ st_gc.n
            @test loc_gc.T ≈ st_gc.T

            grid_s = Exo.SphericalNeutralGrid(
                collect(range(1.0, 3.0; length = 9)); ntheta = 4, nphi = 8
            )
            field_s = Exo.GriddedNeutralField(grid_s, 1; masses = (1.0,), planet_radius = 1.0)
            Exo.sample_to_grid!(field_s, exo_code)
            bg_gs = TP.ExosphereBackground(field_s, scale; species = 1)
            loc_gs = TP._neutral_local_state(bg_gs, SA[1.5, 0.1, 0.2], 0.0)
            @test loc_gs.n > 0.0

            # Multi-species NeutralAtmosphere convenience builders & branching ratios
            ch1 = TP.ChargeExchangeCollision(TP.ConstantCrossSection(2.0e-19))
            ch2 = TP.ChargeExchangeCollision(TP.ConstantCrossSection(1.0e-19))
            natm_tup = TP.NeutralAtmosphere(exo_code, (ch1,))
            @test natm_tup isa TP.NeutralAtmosphere
            natm_multi = TP.NeutralAtmosphere(exo, (ch1,), (ch2,))
            natm_pair = TP.NeutralAtmosphere(exo, 1 => ch1, 2 => (ch2,))
            @test length(natm_multi.species) == 2
            @test length(natm_pair.species) == 2
            @test TP.NeutralAtmosphere(exo_code, scale, (ch1,)) isa TP.NeutralAtmosphere
            @test TP.NeutralAtmosphere(exo_code, scale, 1 => ch1) isa TP.NeutralAtmosphere

            # Verify branching ratio at a fixed point via uniform densities
            pop1 = Exo.NeutralPopulation(
                Exo.NeutralSpecies(; m = Proton.m),
                Exo.ExponentialProfile(1.0, 1.0, Inf);
                temperature = Exo.ConstantTemperature(0.0),
            )
            pop2 = Exo.NeutralPopulation(
                Exo.NeutralSpecies(; m = 16.0 * Proton.m),
                Exo.ExponentialProfile(3.0, 1.0, Inf);
                temperature = Exo.ConstantTemperature(0.0),
            )
            exo_uni = Exo.ExosphereModel(pop1, pop2; planet_radius = 0.5)
            natm_br = TP.NeutralAtmosphere(
                exo_uni,
                1 => TP.ElasticCollision(TP.ConstantCrossSection(2.0e-3)),
                2 => TP.ElasticCollision(TP.ConstantCrossSection(1.0e-3)),
            )
            p_br = prepare(; B = (r, t) -> SA[0.0, 0.0, 0.0], species = Proton)
            rec_br = TP.CollisionEventRecorder(Float64)
            N_br = 2000
            xv_br = zeros(Float64, N_br, 6)
            xv_br[:, 1] .= 2.0
            xv_br[:, 4] .= 1.0e3
            # Run single steps with recorder to measure species selection ratio (n1*σ1 : n2*σ2 = 2 : 3)
            for k in 1:N_br
                prob_k = TraceProblem(SVector{6}(xv_br[k, :]), (0.0, 0.2), p_br)
                solve(
                    prob_k, Boris();
                    dt = 0.2, collisions = natm_br, seed = k, recorder = rec_br,
                )
            end
            n_s1 = count(e -> e.species_idx == Int16(1), rec_br.events)
            n_s2 = count(e -> e.species_idx == Int16(2), rec_br.events)
            @test n_s1 + n_s2 > 500
            @test isapprox(n_s1 / (n_s1 + n_s2), 2.0 / 5.0; atol = 0.03)

            # BiMaxwellianNeutral anisotropic velocity sampling statistics
            ax_tilt = normalize(SA[1.0, 2.0, -1.0])
            u_bi = SA[10.0, -20.0, 30.0]
            vth_perp = 400.0
            vth_para = 1200.0
            vdf_bi = Exo.BiMaxwellianNeutral(; vth_perp, vth_para, u = u_bi, axis = ax_tilt)
            pop_bi = Exo.NeutralPopulation(
                Exo.NeutralSpecies(; m = Proton.m),
                Exo.ExponentialProfile(1.0e20, 0.5, Inf),
                vdf_bi,
            )
            exo_bi = Exo.ExosphereModel(pop_bi; planet_radius = 0.5)
            bg_bi = TP.ExosphereBackground(exo_bi; species = 1)
            @test isbitstype(typeof(bg_bi))
            mcc_bi = TP.MCCCollision(
                bg_bi, TP.ChargeExchangeCollision(TP.ConstantCrossSection(1.0))
            )
            p_bi = prepare(; B = (r, t) -> SA[0.0, 0.0, 0.0], species = Proton)
            N_bi = 4000
            xv_bi_in = zeros(Float64, N_bi, 6)
            xv_bi_in[:, 1] .= 2.0
            xv_bi_in[:, 4] .= 5.0e4
            xv_bi_out = similar(xv_bi_in)
            TP.trace_boris_collisional!(
                xv_bi_out, xv_bi_in, p_bi, 1.0, 0.0, 1, mcc_bi, Boris(); seed = 77,
            )
            v_samples = [SVector{3}(xv_bi_out[i, 4], xv_bi_out[i, 5], xv_bi_out[i, 6]) for i in 1:N_bi]
            v_mean = mean(v_samples)
            @test isapprox(v_mean, u_bi; atol = 40.0)
            v_para = [dot(v - u_bi, ax_tilt) for v in v_samples]
            v_perp_sq = [sum(abs2, (v - u_bi) - vp * ax_tilt) for (v, vp) in zip(v_samples, v_para)]
            # E[v_para^2] = vth_para^2 / 2, E[v_perp^2] = vth_perp^2
            @test isapprox(var(v_para), 0.5 * vth_para^2; rtol = 0.08)
            @test isapprox(mean(v_perp_sq), vth_perp^2; rtol = 0.08)

            # Validation errors
            @test_throws ArgumentError TP.ExosphereBackground(:invalid)
            @test_throws ArgumentError TP.ExosphereBackground(exo; species = 0)
            @test_throws ArgumentError TP.ExosphereBackground(exo; species = 3)
            @test_throws ArgumentError TP.ExosphereBackground(exo; species = 1, kB = -1.0)
            @test_throws ArgumentError TP.ExosphereBackground(pop_O; kB = 0.0)
            @test_throws ArgumentError TP.NeutralAtmosphere(exo, (ch1,))
            @test_throws ArgumentError TP.NeutralAtmosphere(exo, 3 => ch1)
            @test_throws ArgumentError TP.NeutralAtmosphere(exo, 1 => ())
        end
    end

    @testset "Shadowed & Chapman photoionization pickup-ion physics" begin
        let
            # Neutral Na/H atoms launched on dayside vs nightside shadow behind planet
            Rp = 1.0e6
            B0 = 20.0e-9
            E_conv = SA[0.0, 1.0e-3, 0.0]
            B_imf = SA[0.0, 0.0, B0]
            p = prepare(; E = (r, t) -> E_conv, B = (r, t) -> B_imf, species = Proton)

            sc = Exo.ShadowCylinder(; solar_dir = (1.0, 0.0, 0.0), radius = Rp)
            pt_sc = TP.PhotoionizationTransition(5.0, sc)

            # Nightside shadow particle (-2Rp, 0, 0) moving along -x remains neutral (q_state == 0)
            sol_sh = solve(
                TraceProblem(SA[-2.0 * Rp, 0.0, 0.0, 1.0e4, 0.0, 0.0], (0.0, 5.0), p),
                Boris();
                dt = 0.1,
                collisions = pt_sc,
                initial_state = Int8(0),
                seed = 3,
            )
            # Zero E/B deflection inside shadow: ballistic motion x = -2Rp + 1e4 * t, y == 0
            @test sol_sh.u[end][1] ≈ -2.0 * Rp + 5.0e4 rtol = 1.0e-12
            @test sol_sh.u[end][2] == 0.0
            @test sol_sh.u[end][4:6] ≈ SA[1.0e4, 0.0, 0.0] rtol = 1.0e-12

            # ExosphereModel with Chapman optical depth:
            # Dayside photoionizes and picks up into E x B drift; deep nightside stays shadowed
            sp_O = Exo.NeutralSpecies("O")
            pop_O = Exo.NeutralPopulation(
                sp_O,
                Exo.ExponentialProfile(1.0e14, Rp, 1.0e5);
                temperature = Exo.ConstantTemperature(200.0),
            )
            od = Exo.OpticalDepth(; cross_sections = (1.0e-21,), solar_dir = (1.0, 0.0, 0.0), chapman = true)
            exo = Exo.ExosphereModel(pop_O; planet_radius = Rp, optical_depth = od)
            pt_exo = TP.PhotoionizationTransition(2.0, exo; ν_max = 2.0)

            T_g = TP.get_gyroperiod(B0; species = Proton)
            alg_od = OpticalDepthBoris(Boris(); safety = 0.05, max_optical_depth = 0.1, dt_max = 0.25)

            N = 200
            xv_day = zeros(Float64, N, 6)
            xv_day[:, 1] .= 2.0 * Rp
            xv_day[:, 4] .= 1.0e3
            st_day_in = fill(Int8(0), N)
            st_day_out = fill(Int8(-1), N)
            xv_day_out = similar(xv_day)
            TP.trace_boris_collisional!(
                xv_day_out, xv_day, p, 0.5, 0.0, 10, pt_exo, alg_od;
                seed = 19, states_in = st_day_in, states_out = st_day_out,
            )
            # With ν = 2.0 s^-1 over t = 5.0 s on dayside (att ≈ 1), almost all ionize and accelerate
            @test count(==(Int8(1)), st_day_out) > 190
            @test any(i -> st_day_out[i] == Int8(1) && hypot(xv_day_out[i, 5], xv_day_out[i, 6]) > 1.0e3, 1:N)

            xv_night = zeros(Float64, N, 6)
            xv_night[:, 1] .= -2.0 * Rp
            xv_night[:, 4] .= 1.0e3
            st_night_out = fill(Int8(-1), N)
            xv_night_out = similar(xv_night)
            TP.trace_boris_collisional!(
                xv_night_out, xv_night, p, 0.5, 0.0, 10, pt_exo, alg_od;
                seed = 19, states_in = st_day_in, states_out = st_night_out,
            )
            # Deep in geometric shadow of Rp, min_production = 1e-6 keeps almost all neutral
            @test count(==(Int8(0)), st_night_out) == N
            @test all(i -> xv_night_out[i, 5] == 0.0, 1:N)
        end
    end

    @testset "GPU (JLBackend) execution with Exosphere models" begin
        let
            # 1. ExosphereModel + PhotoionizationTransition + ChargeStateCollision on JLBackend
            Rp = 1.0
            sp_H = Exo.NeutralSpecies(; m = Proton.m)
            pop_H = Exo.NeutralPopulation(
                sp_H,
                Exo.ExponentialProfile(1.0e14, Rp, 0.5);
                temperature = Exo.ConstantTemperature(300.0),
            )
            sc = Exo.ShadowCylinder(; solar_dir = (1.0, 0.0, 0.0), radius = Rp)
            exo = Exo.ExosphereModel(pop_H; planet_radius = Rp, shadow = sc)

            p = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 1.0e-5], species = Proton)
            mcc = TP.MCCCollision(
                TP.ExosphereBackground(exo; species = 1),
                TP.ElasticCollision(TP.ConstantCrossSection(1.0e-15)),
            )
            pt = TP.PhotoionizationTransition(2.0, exo; ν_max = 2.0)
            csc = TP.ChargeStateCollision(
                Int8(0) => pt,
                Int8(1) => mcc,
            )

            N = 256
            xv_cpu = zeros(Float64, N, 6)
            xv_cpu[:, 1] .= 2.0
            xv_cpu[:, 4] .= 5.0e3
            st_in_cpu = fill(Int8(0), N)
            xv_out_cpu = similar(xv_cpu)
            st_out_cpu = fill(Int8(-1), N)
            counts_cpu = zeros(Int32, N)

            TP.trace_boris_collisional!(
                xv_out_cpu, xv_cpu, p, 0.05, 0.0, 20, csc, Boris();
                seed = 88, states_in = st_in_cpu, states_out = st_out_cpu,
                collision_counts = counts_cpu,
            )

            xv_gpu = JLArray(xv_cpu)
            xv_out_gpu = JLArray(zeros(Float64, N, 6))
            st_in_gpu = JLArray(st_in_cpu)
            st_out_gpu = JLArray(fill(Int8(-1), N))
            counts_gpu = JLArray(zeros(Int32, N))

            TP.trace_boris_collisional!(
                xv_out_gpu, xv_gpu, p, 0.05, 0.0, 20, csc, Boris();
                seed = 88, states_in = st_in_gpu, states_out = st_out_gpu,
                collision_counts = counts_gpu, backend = JLBackend(),
            )
            @test Array(xv_out_gpu) ≈ xv_out_cpu
            @test Array(st_out_gpu) == st_out_cpu
            @test Array(counts_gpu) == counts_cpu

            # 2. GriddedNeutralField (CartesianNeutralGrid) + MCCCollision on JLBackend
            grid = Exo.CartesianNeutralGrid((-3.0, -3.0, -3.0), (1.0, 1.0, 1.0), (7, 7, 7))
            field = Exo.GriddedNeutralField(grid, 1; masses = (Proton.m,), planet_radius = 0.5)
            Exo.sample_to_grid!(field, exo)
            mcc_grid = TP.MCCCollision(
                TP.ExosphereBackground(field; species = 1),
                TP.ElasticCollision(TP.ConstantCrossSection(1.0e-15)),
            )

            xv_g_out_cpu = similar(xv_cpu)
            counts_g_cpu = zeros(Int32, N)
            TP.trace_boris_collisional!(
                xv_g_out_cpu, xv_cpu, p, 0.05, 0.0, 10, mcc_grid, Boris();
                seed = 99, collision_counts = counts_g_cpu,
            )

            xv_g_out_gpu = JLArray(zeros(Float64, N, 6))
            counts_g_gpu = JLArray(zeros(Int32, N))
            TP.trace_boris_collisional!(
                xv_g_out_gpu, xv_gpu, p, 0.05, 0.0, 10, mcc_grid, Boris();
                seed = 99, collision_counts = counts_g_gpu, backend = JLBackend(),
            )
            @test Array(xv_g_out_gpu) ≈ xv_g_out_cpu
            @test Array(counts_g_gpu) == counts_g_cpu
        end
    end
end

end # module test_exosphere_ext
