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
using Random: Xoshiro
using Statistics: mean, var
using ..test_common: zero_E

struct _MockNonJLBackend <: KernelAbstractions.Backend end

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

            # Clamp negative outputs and zero/NaN energy to zero (avoids Inf * 0 == NaN)
            cs_neg = TP.SpeedCrossSection(g -> g - 10.0; μ = 1.0)
            @test cs_neg(2.0) == 0.0
            @test cs_eq(0.0) == 0.0
            @test cs_eq(NaN) == 0.0

            # Cold co-moving species with singular inverse-power fit must not produce NaNs
            bg_c1 = TP.BackgroundNeutral(m_p, 1.0e20, 0.0)
            bg_c2 = TP.BackgroundNeutral(m_p, 1.0e20, 0.0)
            natm_cold = TP.NeutralAtmosphere(
                TP.MCCCollision(bg_c1, TP.ElasticCollision(cs_eq)),
                TP.MCCCollision(bg_c2, TP.ElasticCollision(TP.ConstantCrossSection(1.0e-18))),
            )
            p_cold = prepare(; B = (r, t) -> SA[0.0, 0.0, 0.0], species = Proton)
            sol_cold = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 0.0, 0.0, 0.0], (0.0, 1.0), p_cold),
                Boris();
                dt = 0.1, collisions = natm_cold, seed = 4,
            )
            @test sol_cold.retcode == ReturnCode.Success
            @test all(isfinite, sol_cold.u[end])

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
            @test_throws ArgumentError TP.SpontaneousTransition(1.0; ν_max = Inf)
            @test_throws ArgumentError TP.MCCCollision(
                bg_i, TP.ElasticCollision(TP.ConstantCrossSection(1.0)); ν_max = Inf,
            )
            @test_throws ArgumentError TP.NeutralAtmosphere(mcc_i; ν_max = Inf)
            @test_throws ArgumentError TP.PhotoionizationTransition(-0.1)
            @test_throws ArgumentError TP.PhotoionizationTransition(Inf)
            @test_throws ArgumentError TP.PhotoionizationTransition(-1.0, (r, t) -> 1.0)
            @test_throws ArgumentError TP.PhotoionizationTransition(Inf, (r, t) -> 1.0)
            @test_throws ArgumentError TP.PhotoionizationTransition(1.0, (r, t) -> 1.0; ν_max = -1.0)

            # Overflow to Inf in Float32 trace precision must error cleanly instead of hanging
            p_f32 = prepare(; B = (r, t) -> SA[0.0f0, 0.0f0, 1.0f-7], species = Proton)
            u0_f32 = SA[0.0f0, 0.0f0, 0.0f0, 1.0f3, 0.0f0, 0.0f0]
            bg_f32 = TP.BackgroundNeutral(Float32(Proton.m), 1.0f18, 0.0f0)
            mcc_f32 = TP.MCCCollision(
                bg_f32, TP.ElasticCollision(TP.ConstantCrossSection(1.0f-19)); ν_max = 1.0e40,
            )
            natm_f32 = TP.NeutralAtmosphere(
                TP.MCCCollision(bg_f32, TP.ElasticCollision(TP.ConstantCrossSection(1.0f-19)));
                ν_max = 1.0e40,
            )
            @test_throws ErrorException solve(
                TraceProblem(u0_f32, (0.0f0, 1.0f-1), p_f32), Boris();
                dt = 1.0f-1, collisions = TP.SpontaneousTransition(1.0f0; ν_max = 1.0e40),
                initial_state = Int8(0), seed = 1,
            )
            @test_throws ErrorException solve(
                TraceProblem(u0_f32, (0.0f0, 1.0f-1), p_f32), Boris();
                dt = 1.0f-1, collisions = mcc_f32, seed = 1,
            )
            @test_throws ErrorException solve(
                TraceProblem(u0_f32, (0.0f0, 1.0f-1), p_f32), Boris();
                dt = 1.0f-1, collisions = natm_f32, seed = 1,
            )

            # Adapt.adapt_structure, ν_max thinning / ν == 0 / ν > ν_max, & BorisPushersExt CPU helpers
            pt_const = TP.PhotoionizationTransition(2.0)
            pt_scaled = TP.PhotoionizationTransition(2.0, (r, t) -> 1.0)
            @test Adapt.adapt(JLBackend(), pt_const) isa TP.SpontaneousTransition
            @test Adapt.adapt(JLBackend(), pt_scaled) isa TP.SpontaneousTransition
            ext_bp = Base.get_extension(TP, :TestParticleBorisPushersKAExt)
            @test ext_bp._adapt_coll_field(pt_scaled.rate, CPU()) === pt_scaled.rate
            @test ext_bp._adapt_collision(pt_scaled, CPU()) === pt_scaled

            rec_vmax = TP.CollisionEventRecorder(Float64)
            sol_vmax = solve(
                prob, Boris();
                dt = 0.1,
                collisions = TP.PhotoionizationTransition(2.0; ν_max = 4.0),
                initial_state = Int8(0),
                seed = 5,
                recorder = rec_vmax,
            )
            @test sol_vmax.retcode == ReturnCode.Success
            @test length(rec_vmax.events) == 1
            @test rec_vmax.events[1].kind == TP.REACTION_PHOTOIONIZATION

            # Null-collision thinning rejection & zero-rate branch under ν_max !== nothing
            xv_thin = zeros(Float64, 500, 6)
            xv_thin[:, 4] .= 1.0e3
            xv_thin_out = similar(xv_thin)
            st_thin_in = fill(Int8(0), 500)
            st_thin_out = fill(Int8(-1), 500)
            TP.trace_boris_collisional!(
                xv_thin_out, xv_thin, p, 0.5, 0.0, 2,
                TP.SpontaneousTransition(0.1; ν_max = 10.0), Boris();
                seed = 123, states_in = st_thin_in, states_out = st_thin_out,
            )
            @test count(==(Int8(0)), st_thin_out) > 400

            xv_zero = zeros(Float64, 50, 6)
            xv_zero_out = similar(xv_zero)
            st_zero_out = fill(Int8(-1), 50)
            TP.trace_boris_collisional!(
                xv_zero_out, xv_zero, p, 5.0, 0.0, 1,
                TP.PhotoionizationTransition(0.0; ν_max = 1.0), Boris();
                seed = 124, states_in = fill(Int8(0), 50), states_out = st_zero_out,
            )
            @test all(==(Int8(0)), st_zero_out)

            @test_throws ErrorException solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 1.0e4, 0.0, 0.0], (0.0, 10.0), p),
                Boris();
                dt = 10.0,
                collisions = TP.SpontaneousTransition(5.0; ν_max = 1.0),
                initial_state = Int8(0),
                seed = 1,
            )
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
            bg_pop_bn = TP.BackgroundNeutral(pop_O)
            @test isbitstype(typeof(bg_O))
            @test isbitstype(typeof(bg_H))
            @test isbitstype(typeof(bg_pop))
            @test bg_pop_bn == bg_pop
            @test TP._neutral_mass(bg_O, Float64) == sp_O.m
            @test TP._neutral_mass(bg_H, Float64) == sp_H.m
            @test TP._neutral_mass(bg_pop, Float64) == sp_O.m

            ext_bp = Base.get_extension(TP, :TestParticleBorisPushersKAExt)
            @test ext_bp._adapt_collision_bg(bg_O, CPU()) === bg_O

            r_day = SA[Rm + 100.0e3, 0.0, 0.0]
            loc_O = TP._neutral_local_state(bg_O, r_day, 0.0)
            st_O = Exo.neutral_state(exo, r_day; species = 1, kB = TP.KB_SI)
            @test loc_O.n ≈ st_O.n
            @test loc_O.u ≈ st_O.u
            @test loc_O.T ≈ st_O.T
            loc_pop = TP._neutral_local_state(bg_pop, r_day, 0.0)
            @test loc_pop.n ≈ st_O.n
            @test loc_pop.u ≈ st_O.u
            @test loc_pop.T ≈ st_O.T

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
            bg_code_bn = TP.BackgroundNeutral(exo_code, scale; species = 1)
            @test bg_code.kB == 1.0
            @test bg_code_bn.kB == 1.0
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

            # Direct NeutralPopulation BiMaxwellian + OpticalDepthBoris rate estimation paths
            bg_pop_bi = TP.ExosphereBackground(pop_bi)
            loc_pop_bi = TP._neutral_local_state(bg_pop_bi, SA[2.0, 0.0, 0.0], 0.0)
            @test loc_pop_bi.n > 0.0
            @test loc_pop_bi.vdf === vdf_bi
            @test TP._local_neutral_u(loc_pop_bi) == u_bi

            p_od = prepare(; B = (r, t) -> SA[0.0, 0.0, 1.0e-5], species = Proton)
            alg_od = OpticalDepthBoris(Boris(); safety = 0.05, max_optical_depth = 0.2, dt_max = 1.0)
            sol_od_iso = solve(
                TraceProblem(SA[r_day[1], 0.0, 0.0, 1.0e4, 0.0, 0.0], (0.0, 0.2), p_od),
                alg_od;
                collisions = TP.MCCCollision(
                    bg_O, TP.ElasticCollision(TP.ConstantCrossSection(1.0e-19))
                ),
                seed = 71,
            )
            @test sol_od_iso.retcode == ReturnCode.Success
            sol_od_zeroT = solve(
                TraceProblem(SA[2.0, 0.0, 0.0, 1.0e3, 0.0, 0.0], (0.0, 0.1), p_od),
                alg_od;
                collisions = TP.MCCCollision(
                    TP.ExosphereBackground(pop1),
                    TP.ElasticCollision(TP.ConstantCrossSection(1.0e-3)),
                ),
                seed = 72,
            )
            @test sol_od_zeroT.retcode == ReturnCode.Success
            sol_od_bi = solve(
                TraceProblem(SA[2.0, 0.0, 0.0, 5.0e4, 0.0, 0.0], (0.0, 0.01), p_od),
                alg_od;
                collisions = TP.MCCCollision(
                    bg_bi, TP.ChargeExchangeCollision(TP.ConstantCrossSection(1.0e-22))
                ),
                seed = 73,
            )
            @test sol_od_bi.retcode == ReturnCode.Success

            # Validation errors
            @test_throws ArgumentError TP.ExosphereBackground(:invalid)
            @test_throws ArgumentError TP.ExosphereBackground(exo; species = 0)
            @test_throws ArgumentError TP.ExosphereBackground(exo; species = 3)
            @test_throws ArgumentError TP.ExosphereBackground(exo; species = 1, kB = -1.0)
            @test_throws ArgumentError TP.ExosphereBackground(pop_O; kB = 0.0)
            @test_throws ArgumentError TP.NeutralAtmosphere(exo, (ch1,))
            @test_throws ArgumentError TP.NeutralAtmosphere(exo, (), ())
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

            # Adapt & validation errors for Exosphere PhotoionizationTransition overloads
            @test Adapt.adapt(JLBackend(), pt_sc).rate === pt_sc.rate
            @test_throws ArgumentError TP.PhotoionizationTransition(-1.0, exo)
            @test_throws ArgumentError TP.PhotoionizationTransition(Inf, exo)
            @test_throws ArgumentError TP.PhotoionizationTransition(-1.0, sc)
            @test_throws ArgumentError TP.PhotoionizationTransition(Inf, sc)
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

            # 3. _ScaledRate callable attenuation & _ShadowPhotoRate on JLBackend
            pt_callable = TP.PhotoionizationTransition(
                2.0, (r, t) -> r[1] >= 0.0 ? 1.0 : 0.0; ν_max = 2.0
            )
            pt_shadow = TP.PhotoionizationTransition(2.0, sc; ν_max = 2.0)
            xv_mix = zeros(Float64, N, 6)
            xv_mix[1:(N ÷ 2), 1] .= 2.0
            xv_mix[((N ÷ 2) + 1):end, 1] .= -2.0
            xv_mix[:, 4] .= 1.0e3
            for pt_m in (pt_callable, pt_shadow)
                xv_m_cpu = similar(xv_mix)
                st_m_cpu = fill(Int8(-1), N)
                TP.trace_boris_collisional!(
                    xv_m_cpu, xv_mix, p, 0.05, 0.0, 10, pt_m, Boris();
                    seed = 77, states_in = st_in_cpu, states_out = st_m_cpu,
                )
                xv_m_gpu = JLArray(zeros(Float64, N, 6))
                st_m_gpu = JLArray(fill(Int8(-1), N))
                TP.trace_boris_collisional!(
                    xv_m_gpu, JLArray(xv_mix), p, 0.05, 0.0, 10, pt_m, Boris();
                    seed = 77, states_in = st_in_gpu, states_out = st_m_gpu,
                    backend = JLBackend(),
                )
                @test Array(xv_m_gpu) ≈ xv_m_cpu
                @test Array(st_m_gpu) == st_m_cpu
            end
        end
    end

    @testset "Volumetric pickup-ion / photoion sampler (sample_photoions)" begin
        let
            # 1. Analytic production rate check on uniform box with NoAttenuation
            sp_h = Exo.NeutralSpecies(; m = Proton.m)
            n0_uni = 1.0e12
            pop_uni = Exo.NeutralPopulation(
                sp_h,
                Exo.ExponentialProfile(n0_uni, 0.5, Inf);
                velocity = Exo.ConstantVelocity((1.0e3, -2.0e3, 3.0e3)),
                temperature = Exo.ConstantTemperature(400.0),
            )
            exo_uni = Exo.ExosphereModel(pop_uni; planet_radius = 0.5)
            grid_uni = Exo.CartesianNeutralGrid((1.5, -0.5, -0.5), (1.0, 1.0, 1.0), (2, 2, 2))
            ν_uni = 2.5e-6
            # Box spans x in [1.0, 3.0], y in [-1.0, 1.0], z in [-1.0, 1.0] -> volume = 8.0
            res_uni = TP.sample_photoions(Xoshiro(11), exo_uni, grid_uni, ν_uni, 4000)
            @test size(res_uni.xv) == (4000, 6)
            @test length(res_uni.weights) == 4000
            @test res_uni.total_rate ≈ ν_uni * n0_uni * 8.0 rtol = 1.0e-12
            @test sum(res_uni.weights) ≈ res_uni.total_rate rtol = 1.0e-12
            @test all(i -> res_uni.xv[i, 1] >= 1.0 && res_uni.xv[i, 1] <= 3.0, 1:4000)
            # Velocity statistics match ConstantVelocity + ConstantTemperature
            v_samp = [SVector{3}(res_uni.xv[i, 4], res_uni.xv[i, 5], res_uni.xv[i, 6]) for i in 1:4000]
            @test isapprox(mean(v_samp), SA[1.0e3, -2.0e3, 3.0e3]; atol = 150.0)
            vth_exp = sqrt(2 * TP.KB_SI * 400.0 / Proton.m)
            @test isapprox(var(first.(v_samp)), 0.5 * vth_exp^2; rtol = 0.08)

            # Reproducibility with seeded Xoshiro
            res_uni2 = TP.sample_photoions(Xoshiro(11), exo_uni, grid_uni, ν_uni, 4000)
            @test res_uni2.xv == res_uni.xv
            @test res_uni2.weights == res_uni.weights

            # dt keyword scales weights by dt
            dt_samp = 0.25
            res_dt = TP.sample_photoions(
                Xoshiro(11), exo_uni, grid_uni, ν_uni, 4000; dt = dt_samp,
            )
            @test sum(res_dt.weights) ≈ res_uni.total_rate * dt_samp rtol = 1.0e-12

            # 2. ShadowCylinder & OpticalDepth(; chapman = true) exclusion + r >= rcut
            Rp = 3.39e6
            sp_o = Exo.NeutralSpecies("O")
            pop_o = Exo.NeutralPopulation(
                sp_o,
                Exo.ExponentialProfile(1.0e14, Rp, 5.0e5);
                velocity = Exo.CorotationVelocity((0.0, 0.0, 7.0e-5)),
                temperature = Exo.ConstantTemperature(300.0),
            )
            sc = Exo.ShadowCylinder(; solar_dir = (1.0, 0.0, 0.0), radius = Rp)
            exo_sc = Exo.ExosphereModel(pop_o; planet_radius = Rp, shadow = sc)
            res_sc = TP.sample_photoions(
                Xoshiro(21), exo_sc, (-2.5 * Rp, -2.0 * Rp, -2.0 * Rp),
                (2.5 * Rp, 2.0 * Rp, 2.0 * Rp), (5, 4, 4), 1.0e-6, 1500,
            )
            @test sum(res_sc.weights) ≈ res_sc.total_rate rtol = 1.0e-12
            for i in 1:1500
                r_i = SVector{3}(res_sc.xv[i, 1], res_sc.xv[i, 2], res_sc.xv[i, 3])
                @test norm(r_i) >= Rp
                @test !Exo.in_shadow(sc, r_i)
            end

            od_ch = Exo.OpticalDepth(;
                cross_sections = (1.0e-21,), solar_dir = (1.0, 0.0, 0.0), chapman = true,
            )
            exo_ch = Exo.ExosphereModel(pop_o; planet_radius = Rp, optical_depth = od_ch)
            res_ch = TP.sample_photoions(
                Xoshiro(22), exo_ch, (-2.0 * Rp, -2.0 * Rp, -2.0 * Rp),
                (2.0 * Rp, 2.0 * Rp, 2.0 * Rp), (4, 4, 4), 1.0e-6, 500,
            )
            @test res_ch.total_rate > 0.0
            @test all(i -> norm(res_ch.xv[i, 1:3]) >= Rp, 1:500)

            # 3. BiMaxwellianNeutral VDF sampling statistics
            ax_bi = normalize(SA[0.0, 1.0, 1.0])
            u_bi = SA[500.0, -300.0, 100.0]
            vdf_bi = Exo.BiMaxwellianNeutral(;
                vth_perp = 600.0, vth_para = 1800.0, u = u_bi, axis = ax_bi,
            )
            pop_bi = Exo.NeutralPopulation(
                sp_h, Exo.ExponentialProfile(1.0e12, 0.5, Inf), vdf_bi,
            )
            exo_bi = Exo.ExosphereModel(pop_bi; planet_radius = 0.5)
            res_bi = TP.sample_photoions(
                Xoshiro(33), exo_bi, (1.0, -1.0, -1.0), (2.0, 1.0, 1.0), (2, 2, 2),
                1.0e-6, 3000,
            )
            vb_samp = [SVector{3}(res_bi.xv[i, 4], res_bi.xv[i, 5], res_bi.xv[i, 6]) for i in 1:3000]
            @test isapprox(mean(vb_samp), u_bi; atol = 80.0)
            vp_bi = [dot(v - u_bi, ax_bi) for v in vb_samp]
            @test isapprox(var(vp_bi), 0.5 * 1800.0^2; rtol = 0.08)

            # 4. GriddedNeutralField & UnitScale overloads + tracing sampled states + 1D/2D + wrappers
            scale = Exo.UnitScale(;
                length = Rp, density = 1.0e12, velocity = 1.0e5, mass = Proton.m,
            )
            pop_code = Exo.NeutralPopulation(
                Exo.NeutralSpecies(scale, "O"),
                Exo.ExponentialProfile(50.0, 1.0, 0.4);
                temperature = Exo.ConstantTemperature(0.02),
            )
            exo_code = Exo.ExosphereModel(pop_code; planet_radius = 1.0)
            grid_code = Exo.CartesianNeutralGrid((-2.0, -2.0, -2.0), (0.5, 0.5, 0.5), (9, 9, 9))
            field_code = Exo.GriddedNeutralField(
                grid_code, 1; masses = (16.0,), planet_radius = 1.0,
            )
            Exo.sample_to_grid!(field_code, exo_code)
            res_fld = TP.sample_photoions(
                Xoshiro(44), field_code, scale, 1.0e-3, 128; FT = Float64,
            )
            @test size(res_fld.xv) == (128, 6)
            @test sum(res_fld.weights) ≈ res_fld.total_rate rtol = 1.0e-12

            for res_w in (
                    TP.sample_photoions(exo_uni, grid_uni, ν_uni, 16),
                    TP.sample_photoions(Xoshiro(12), exo_code, grid_code, scale, 1.0e-3, 16),
                    TP.sample_photoions(exo_code, grid_code, scale, 1.0e-3, 16),
                    TP.sample_photoions(
                        exo_uni, (1.0, -1.0, -1.0), (3.0, 1.0, 1.0), (2, 2, 2), ν_uni, 16
                    ),
                    TP.sample_photoions(
                        Xoshiro(13), exo_code, (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0),
                        (2, 2, 2), scale, 1.0e-3, 16,
                    ),
                    TP.sample_photoions(
                        exo_code, (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0),
                        (2, 2, 2), scale, 1.0e-3, 16,
                    ),
                    TP.sample_photoions(Xoshiro(14), field_code, 1.0e-3, 16),
                    TP.sample_photoions(field_code, 1.0e-3, 16),
                    TP.sample_photoions(field_code, scale, 1.0e-3, 16),
                )
                @test size(res_w.xv) == (16, 6)
                @test sum(res_w.weights) ≈ res_w.total_rate rtol = 1.0e-12
            end

            res_1d = TP.sample_photoions(Xoshiro(15), exo_uni, (1.0,), (3.0,), (2,), ν_uni, 16)
            @test all(==(0.0), res_1d.xv[:, 2:3])
            res_2d = TP.sample_photoions(
                Xoshiro(16), exo_uni, (1.0, -1.0), (3.0, 1.0), (2, 2), ν_uni, 16
            )
            @test all(==(0.0), res_2d.xv[:, 3])

            # Straddling-cell sampling always stays inside both the cell box and r >= rcut
            pop_str = Exo.NeutralPopulation(
                sp_h,
                Exo.ExponentialProfile(n0_uni, 0.5, 0.2);
                temperature = Exo.ConstantTemperature(400.0),
            )
            exo_str = Exo.ExosphereModel(pop_str; planet_radius = 0.5)
            grid_cent = Exo.CartesianNeutralGrid((0.0, 0.0, 0.0), (2.0, 2.0, 2.0), (1, 1, 1))
            res_str0 = TP.sample_photoions(
                Xoshiro(17), exo_str, grid_cent, ν_uni, 64; rcut = 1.2,
            )
            @test all(
                i -> norm(res_str0.xv[i, 1:3]) >= 1.2 && all(abs.(res_str0.xv[i, 1:3]) .<= 1.0),
                1:64,
            )
            grid_off = Exo.CartesianNeutralGrid((0.05, 0.0, 0.0), (2.0, 2.0, 2.0), (1, 1, 1))
            res_stroff = TP.sample_photoions(
                Xoshiro(18), exo_str, grid_off, ν_uni, 64; rcut = 1.25,
            )
            @test all(
                i -> norm(res_stroff.xv[i, 1:3]) >= 1.25 &&
                    0.05 - 1.0 <= res_stroff.xv[i, 1] <= 0.05 + 1.0 &&
                    abs(res_stroff.xv[i, 2]) <= 1.0 &&
                    abs(res_stroff.xv[i, 3]) <= 1.0,
                1:64,
            )

            # Translated model (world coordinates vs radial cutoff + mixed Float64/Float32 precision)
            pop_tr = Exo.NeutralPopulation(
                sp_h,
                Exo.ExponentialProfile(n0_uni, 1.0, 0.5; center = (10.0, 0.0, 0.0));
                temperature = Exo.ConstantTemperature(400.0),
            )
            exo_tr = Exo.ExosphereModel(pop_tr; planet_radius = 1.0, center = (10.0, 0.0, 0.0))
            res_tr = TP.sample_photoions(
                Xoshiro(19), exo_tr, (11.0, -1.0, -1.0), (13.0, 1.0, 1.0),
                (2, 2, 2), ν_uni, 256; FT = Float32,
            )
            @test eltype(res_tr.xv) === Float32
            @test res_tr.total_rate > 0.0f0
            @test all(
                i -> 11.0f0 <= res_tr.xv[i, 1] <= 13.0f0 &&
                    -1.0f0 <= res_tr.xv[i, 2] <= 1.0f0 &&
                    -1.0f0 <= res_tr.xv[i, 3] <= 1.0f0 &&
                    norm(res_tr.xv[i, 1:3] - SA[10.0f0, 0.0f0, 0.0f0]) >= 1.0f0,
                1:256,
            )

            # Single-cell rate-proportional sampling along steep exponential profile (not uniform)
            H_steep = 0.3
            exo_steep = Exo.ExosphereModel(
                Exo.NeutralPopulation(
                    sp_h,
                    Exo.ExponentialProfile(n0_uni, 1.0, H_steep);
                    temperature = Exo.ConstantTemperature(10.0),
                );
                planet_radius = 0.5,
            )
            res_steep = TP.sample_photoions(
                Xoshiro(20), exo_steep, (1.0, -0.05, -0.05), (3.0, 0.05, 0.05),
                (1, 1, 1), ν_uni, 2000,
            )
            x_mean_analytic = (1.0 + H_steep) - 2.0 * exp(-2.0 / H_steep) / (1.0 - exp(-2.0 / H_steep))
            @test isapprox(mean(res_steep.xv[:, 1]), x_mean_analytic; atol = 0.05)

            ext_exo = Base.get_extension(TP, :TestParticleExosphereExt)
            @test_throws ArgumentError ext_exo._sample_in_leaf(
                Xoshiro(1), exo_str, SA[0.0, 0.0, 0.0], SA[2.0, 2.0, 2.0],
                1.0, 1, nothing, ν_uni, SA[0.0, 0.0, 0.0], 1.2; max_tries = 0,
            )

            p_tr = prepare(;
                E = (r, t) -> SA[0.0, 1.0e-3, 0.0],
                B = (r, t) -> SA[0.0, 0.0, 20.0e-9],
                species = Proton,
            )
            xv_tr_out = similar(res_sc.xv[1:64, :])
            TP.trace_boris_collisional!(
                xv_tr_out, res_sc.xv[1:64, :], p_tr, 0.1, 0.0, 10, TP.NoCollision(), Boris(),
            )
            @test all(isfinite, xv_tr_out)

            # 5. Validation errors
            @test_throws ArgumentError TP.sample_photoions(:invalid)
            @test_throws ArgumentError TP.sample_photoions(exo_uni, grid_uni, ν_uni, 0)
            @test_throws ArgumentError TP.sample_photoions(exo_uni, grid_uni, 0.0, 10)
            @test_throws ArgumentError TP.sample_photoions(exo_uni, grid_uni, ν_uni, 10; dt = 0.0)
            @test_throws ArgumentError TP.sample_photoions(exo_uni, grid_uni, ν_uni, 10; species = 2)
            @test_throws ArgumentError TP.sample_photoions(exo_uni, grid_uni, ν_uni, 10; kB = 0.0)
            @test_throws ArgumentError TP.sample_photoions(
                exo_sc, (-0.5 * Rp, -0.5 * Rp, -0.5 * Rp), (0.5 * Rp, 0.5 * Rp, 0.5 * Rp),
                (2, 2, 2), 1.0e-6, 10,
            )
            @test_throws ArgumentError TP.sample_photoions(
                exo_uni, (1.0, 0.0), (0.0, 1.0), (2, 2), ν_uni, 10,
            )
            @test_throws ArgumentError TP.sample_photoions(
                exo_uni, (1.0, 2.0), (2.0, 3.0, 4.0), (2, 2), ν_uni, 10,
            )
            @test_throws ArgumentError TP.sample_photoions(
                exo_uni, (1.0, 1.0, 1.0), (2.0, 2.0, 2.0), (2, 0, 2), ν_uni, 10,
            )
        end
    end

    @testset "Two-way ExosphereRecorder (conservation & ENA deposition)" begin
        let
            # 1. Exact momentum & energy conservation for elastic scattering (single solve & batch)
            grid_c = Exo.CartesianNeutralGrid((-4.0, -4.0, -4.0), (1.0, 1.0, 1.0), (9, 9, 9))
            field_el = Exo.GriddedNeutralField(
                grid_c, 1; masses = (Proton.m,), two_way = true,
            )
            fill!(field_el.n, 1.0e18)
            fill!(field_el.T, 300.0)
            p0 = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 1.0e-6], species = Proton)
            mcc_el = TP.MCCCollision(
                TP.ExosphereBackground(field_el; species = 1),
                TP.ElasticCollision(TP.ConstantCrossSection(1.0e-15)),
            )
            w_p = 2.5
            rec_el = TP.ExosphereRecorder(field_el; species = Proton, weight = w_p)

            u0 = SA[0.2, -0.3, 0.1, 2.0e4, 1.0e4, -0.5e4]
            sol_el = solve(
                TraceProblem(u0, (0.0, 1.0e-3), p0), Boris();
                dt = 1.0e-4, collisions = mcc_el, seed = 12, recorder = rec_el,
            )
            @test sol_el.retcode == ReturnCode.Success
            sbuf_el = Exo.neutral_sources(field_el)
            @test sum(sbuf_el.dn) == 0.0
            Δp_ion = w_p * Proton.m * (sol_el.u[end][4:6] - u0[4:6])
            ΔE_ion = 0.5 * w_p * Proton.m * (sum(abs2, sol_el.u[end][4:6]) - sum(abs2, u0[4:6]))
            # Zero E field: |v| changes only via collisions, and B only rotates v so use B = 0 check
            p_nob = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 0.0], species = Proton)
            empty!(rec_el)
            @test sum(sbuf_el.dn) == 0.0
            @test sum(sbuf_el.dE) == 0.0
            @test sum(sbuf_el.dmom) == SA[0.0, 0.0, 0.0]

            N_el = 200
            xv_el_in = zeros(Float64, N_el, 6)
            xv_el_in[:, 1] .= 0.3
            xv_el_in[:, 2] .= -0.4
            xv_el_in[:, 4] .= 3.0e4
            xv_el_out = similar(xv_el_in)
            counts_el = zeros(Int32, N_el)
            TP.trace_boris_collisional!(
                xv_el_out, xv_el_in, p_nob, 1.0e-4, 0.0, 10, mcc_el, Boris();
                seed = 31, collision_counts = counts_el, recorder = rec_el,
            )
            @test sum(counts_el) > 0
            @test sum(sbuf_el.dn) == 0.0
            Δp_batch = sum(
                i -> w_p * Proton.m * (
                    SVector{3}(xv_el_out[i, 4], xv_el_out[i, 5], xv_el_out[i, 6]) -
                        SVector{3}(xv_el_in[i, 4], xv_el_in[i, 5], xv_el_in[i, 6])
                ),
                1:N_el,
            )
            ΔE_batch = sum(
                i -> 0.5 * w_p * Proton.m * (
                    (xv_el_out[i, 4]^2 + xv_el_out[i, 5]^2 + xv_el_out[i, 6]^2) -
                        (xv_el_in[i, 4]^2 + xv_el_in[i, 5]^2 + xv_el_in[i, 6]^2)
                ),
                1:N_el,
            )
            @test sum(sbuf_el.dmom) + Δp_batch ≈ SA[0.0, 0.0, 0.0] atol = 1.0e-22
            @test sum(sbuf_el.dE) + ΔE_batch ≈ 0.0 atol = 1.0e-18

            # Multithreaded reproducibility with same seed
            field_el2 = Exo.GriddedNeutralField(
                grid_c, 1; masses = (Proton.m,), two_way = true,
            )
            fill!(field_el2.n, 1.0e18)
            fill!(field_el2.T, 300.0)
            rec_el2 = TP.ExosphereRecorder(field_el2; species = Proton, weight = w_p)
            xv_el_out2 = similar(xv_el_in)
            TP.trace_boris_collisional!(
                xv_el_out2, xv_el_in, p_nob, 1.0e-4, 0.0, 10, mcc_el, Boris();
                seed = 31, recorder = rec_el2,
            )
            @test sum(Exo.neutral_sources(field_el2).dmom) ≈ sum(sbuf_el.dmom) rtol = 1.0e-12
            @test sum(Exo.neutral_sources(field_el2).dE) ≈ sum(sbuf_el.dE) rtol = 1.0e-12

            # 2. ChargeExchangeCollision conservation + NeutralParticleBuffer ENA recording (no double counting)
            field_cx = Exo.GriddedNeutralField(
                grid_c, 1; masses = (Proton.m,), two_way = true, particle_capacity = 64,
            )
            fill!(field_cx.n, 1.0e20)
            fill!(field_cx.T, 0.0)
            u_cx_bg = SA[1.0e2, 0.0, 0.0]
            fill!(field_cx.u, u_cx_bg)
            mcc_cx = TP.MCCCollision(
                TP.ExosphereBackground(field_cx; species = 1),
                TP.ChargeExchangeCollision(TP.ConstantCrossSection(1.0e-14)),
            )
            rec_cx = TP.ExosphereRecorder(field_cx; species = Proton, weight = 3.0)
            u_cx0 = SA[0.25, 0.15, -0.35, 2.5e4, -1.0e4, 0.5e4]
            sol_cx = solve(
                TraceProblem(u_cx0, (0.0, 1.0e-4), p_nob), Boris();
                dt = 1.0e-4, collisions = mcc_cx, seed = 9, recorder = rec_cx,
            )
            enas = Exo.active_particles(Exo.neutral_particles(field_cx))
            @test length(enas) == 1
            @test enas[1].vel ≈ SA[2.5e4, -1.0e4, 0.5e4]
            @test enas[1].mass == Proton.m
            @test enas[1].weight == 3.0
            @test enas[1].species == Int32(1)
            sbuf_cx = Exo.neutral_sources(field_cx)
            # Kinetic-ENA mode removes only the consumed target neutral from field.sources
            @test sum(sbuf_cx.dn) ≈ -3.0 rtol = 1.0e-12
            @test sum(sbuf_cx.dn) + sum(p -> p.weight, enas) ≈ 0.0 atol = 1.0e-12
            @test sum(sbuf_cx.dmom) ≈ -(3.0 * Proton.m) * u_cx_bg atol = 1.0e-22
            @test sum(sbuf_cx.dE) ≈ -0.5 * 3.0 * Proton.m * sum(abs2, u_cx_bg) atol = 1.0e-18
            Δp_cx = 3.0 * Proton.m * (sol_cx.u[end][4:6] - u_cx0[4:6])
            ΔE_cx = 0.5 * 3.0 * Proton.m * (sum(abs2, sol_cx.u[end][4:6]) - sum(abs2, u_cx0[4:6]))
            p_ena = sum(p -> p.weight * p.mass * p.vel, enas)
            E_ena = sum(p -> 0.5 * p.weight * p.mass * sum(abs2, p.vel), enas)
            @test sum(sbuf_cx.dmom) + p_ena + Δp_cx ≈ SA[0.0, 0.0, 0.0] atol = 1.0e-22
            @test sum(sbuf_cx.dE) + E_ena + ΔE_cx ≈ 0.0 atol = 1.0e-18

            # Fluid-mode CX (record_ena = false) conserves total ion + fluid-neutral moments
            field_cx_fl = Exo.GriddedNeutralField(
                grid_c, 1; masses = (Proton.m,), two_way = true,
            )
            fill!(field_cx_fl.n, 1.0e20)
            fill!(field_cx_fl.T, 0.0)
            fill!(field_cx_fl.u, u_cx_bg)
            mcc_cx_fl = TP.MCCCollision(
                TP.ExosphereBackground(field_cx_fl; species = 1),
                TP.ChargeExchangeCollision(TP.ConstantCrossSection(1.0e-14)),
            )
            rec_cx_fl = TP.ExosphereRecorder(
                field_cx_fl; species = Proton, weight = 3.0, record_ena = false,
            )
            sol_cx_fl = solve(
                TraceProblem(u_cx0, (0.0, 1.0e-4), p_nob), Boris();
                dt = 1.0e-4, collisions = mcc_cx_fl, seed = 9, recorder = rec_cx_fl,
            )
            sbuf_cx_fl = Exo.neutral_sources(field_cx_fl)
            @test sum(sbuf_cx_fl.dn) == 0.0
            Δp_fl = 3.0 * Proton.m * (sol_cx_fl.u[end][4:6] - u_cx0[4:6])
            ΔE_fl = 0.5 * 3.0 * Proton.m * (sum(abs2, sol_cx_fl.u[end][4:6]) - sum(abs2, u_cx0[4:6]))
            @test sum(sbuf_cx_fl.dmom) + Δp_fl ≈ SA[0.0, 0.0, 0.0] atol = 1.0e-22
            @test sum(sbuf_cx_fl.dE) + ΔE_fl ≈ 0.0 atol = 1.0e-18

            # Component index routing: component 2 via standalone MCCCollision & NeutralAtmosphere(2 => ...)
            m_sp2 = 16.0 * Proton.m
            u_sp2 = SA[-400.0, 250.0, 100.0]
            ch_sp2 = TP.ChargeExchangeCollision(TP.ConstantCrossSection(1.0e-14))
            for use_natm in (false, true)
                field_2c = Exo.GriddedNeutralField(
                    grid_c, 2; masses = (Proton.m, m_sp2), two_way = true, particle_capacity = 32,
                )
                fill!(@view(field_2c.n[:, :, :, 2]), 1.0e20)
                fill!(field_2c.T, 0.0)
                fill!(@view(field_2c.u[:, :, :, 2]), u_sp2)
                rec_2c = TP.ExosphereRecorder(field_2c; species = Proton, weight = 2.0)
                mod_2c = use_natm ? TP.NeutralAtmosphere(field_2c, 2 => ch_sp2) :
                    TP.MCCCollision(TP.ExosphereBackground(field_2c; species = 2), ch_sp2)
                solve(
                    TraceProblem(u_cx0, (0.0, 1.0e-4), p_nob), Boris();
                    dt = 1.0e-4, collisions = mod_2c, seed = 9, recorder = rec_2c,
                )
                sbuf_2c = Exo.neutral_sources(field_2c)
                @test all(iszero, @view(sbuf_2c.dn[:, :, :, 1]))
                @test sum(@view(sbuf_2c.dn[:, :, :, 2])) ≈ -2.0 rtol = 1.0e-12
                @test sum(@view(sbuf_2c.dmom[:, :, :, 2])) ≈ -(2.0 * m_sp2) * u_sp2 atol = 1.0e-22
                enas_2c = Exo.active_particles(Exo.neutral_particles(field_2c))
                @test length(enas_2c) == 1
                @test enas_2c[1].species == Int32(2)
            end

            # Batch CX + local recorder clone & merge for NeutralParticleBuffer
            xv_cx_in = zeros(Float64, 64, 6)
            xv_cx_in[:, 1] .= 0.2
            xv_cx_in[:, 4] .= 2.5e4
            xv_cx_out = similar(xv_cx_in)
            TP.trace_boris_collisional!(
                xv_cx_out, xv_cx_in, p_nob, 1.0e-4, 0.0, 1, mcc_cx, Boris();
                seed = 10, recorder = rec_cx,
            )
            @test length(Exo.active_particles(Exo.neutral_particles(field_cx))) > 1
            loc_cx = TP._make_local_recorder(rec_cx)
            TP._record_event!(
                loc_cx, 0.0, SA[0.1, 0.2, 0.3], SA[1.0e4, 0.0, 0.0], SA[0.0, 0.0, 0.0],
                0.0, 0.0, TP.REACTION_CHARGE_EXCHANGE, Int16(1), Int16(1), Int8(1), Int8(1),
            )
            n_before_merge = length(Exo.active_particles(Exo.neutral_particles(field_cx)))
            TP._merge_recorder!(rec_cx, loc_cx)
            @test length(Exo.active_particles(Exo.neutral_particles(field_cx))) == n_before_merge + 1

            # ENA-only field (two_way = false, particle_capacity > 0 => sources === nothing)
            field_ena = Exo.GriddedNeutralField(
                grid_c, 1; masses = (Proton.m,), two_way = false, particle_capacity = 32,
            )
            fill!(field_ena.n, 1.0e20)
            fill!(field_ena.T, 0.0)
            mcc_ena = TP.MCCCollision(
                TP.ExosphereBackground(field_ena; species = 1),
                TP.ChargeExchangeCollision(TP.ConstantCrossSection(1.0e-14)),
            )
            rec_ena = TP.ExosphereRecorder(field_ena; species = Proton, weight = 1.0)
            solve(
                TraceProblem(u_cx0, (0.0, 1.0e-4), p_nob), Boris();
                dt = 1.0e-4, collisions = mcc_ena, seed = 9, recorder = rec_ena,
            )
            @test length(Exo.active_particles(Exo.neutral_particles(field_ena))) >= 1
            loc_ena = TP._make_local_recorder(rec_ena)
            @test loc_ena.field.sources === nothing
            TP._merge_recorder!(rec_ena, loc_ena)
            @test TP._sync_recorder_from_backend!(rec_ena, loc_ena) === nothing
            @test TP._sync_recorder_from_backend!(rec_el, rec_el) === nothing

            # 3. Neutral depletion for IonizationCollision, ElectronCaptureCollision, PhotoionizationTransition
            field_dep = Exo.GriddedNeutralField(
                grid_c, 1; masses = (Proton.m,), two_way = true,
            )
            fill!(field_dep.n, 1.0e20)
            fill!(field_dep.T, 0.0)
            rec_dep = TP.ExosphereRecorder(field_dep; species = Proton, weight = 1.5)
            for mod_dep in (
                    TP.MCCCollision(
                        TP.ExosphereBackground(field_dep; species = 1),
                        TP.IonizationCollision(TP.ConstantCrossSection(1.0e-14), 13.6 * TP.eV),
                    ),
                    TP.MCCCollision(
                        TP.ExosphereBackground(field_dep; species = 1),
                        TP.ElectronCaptureCollision(TP.ConstantCrossSection(1.0e-14)),
                    ),
                    TP.PhotoionizationTransition(1.0e6),
                )
                empty!(rec_dep)
                ev_rec = TP.CollisionEventRecorder(Float64)
                st_init = mod_dep isa TP.SpontaneousTransition ? Int8(0) : Int8(1)
                solve(
                    TraceProblem(SA[0.0, 0.0, 0.0, 2.0e5, 0.0, 0.0], (0.0, 1.0e-5), p_nob),
                    Boris();
                    dt = 1.0e-5, collisions = mod_dep, initial_state = st_init,
                    seed = 15, recorder = rec_dep,
                )
                solve(
                    TraceProblem(SA[0.0, 0.0, 0.0, 2.0e5, 0.0, 0.0], (0.0, 1.0e-5), p_nob),
                    Boris();
                    dt = 1.0e-5, collisions = mod_dep, initial_state = st_init,
                    seed = 15, recorder = ev_rec,
                )
                n_ev = length(ev_rec.events)
                @test n_ev >= 1
                @test sum(Exo.neutral_sources(field_dep).dn) ≈ -1.5 * n_ev rtol = 1.0e-12
            end

            # Already-charged transition (+1 -> +2) must NOT subtract from neutral background
            empty!(rec_dep)
            solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 2.0e5, 0.0, 0.0], (0.0, 1.0e-5), p_nob),
                Boris();
                dt = 1.0e-5,
                collisions = TP.PhotoionizationTransition(1.0e6; new_state = Int8(2)),
                initial_state = Int8(1),
                seed = 15,
                recorder = rec_dep,
            )
            @test sum(Exo.neutral_sources(field_dep).dn) == 0.0
            @test sum(Exo.neutral_sources(field_dep).dmom) == SA[0.0, 0.0, 0.0]
            @test sum(Exo.neutral_sources(field_dep).dE) == 0.0

            # Capture against a moving target neutral removes the target's exact moments
            m_cap_n = 4.0 * Proton.m
            u_cap_n = SA[500.0, -300.0, 200.0]
            field_cap = Exo.GriddedNeutralField(
                grid_c, 1; masses = (m_cap_n,), two_way = true,
            )
            fill!(field_cap.n, 1.0e20)
            fill!(field_cap.T, 0.0)
            fill!(field_cap.u, u_cap_n)
            mcc_cap = TP.MCCCollision(
                TP.ExosphereBackground(field_cap; species = 1),
                TP.ElectronCaptureCollision(TP.ConstantCrossSection(1.0e-14), 0.0),
            )
            rec_cap = TP.ExosphereRecorder(field_cap; species = Proton, weight = 2.0)
            ev_cap = TP.CollisionEventRecorder(Float64)
            solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 2.0e5, 0.0, 0.0], (0.0, 1.0e-5), p_nob),
                Boris();
                dt = 1.0e-5, collisions = mcc_cap, initial_state = Int8(1), seed = 15,
                recorder = rec_cap,
            )
            solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 2.0e5, 0.0, 0.0], (0.0, 1.0e-5), p_nob),
                Boris();
                dt = 1.0e-5, collisions = mcc_cap, initial_state = Int8(1), seed = 15,
                recorder = ev_cap,
            )
            n_cap = length(ev_cap.events)
            @test n_cap == 1
            sbuf_cap = Exo.neutral_sources(field_cap)
            @test sum(sbuf_cap.dn) ≈ -2.0 * n_cap rtol = 1.0e-12
            @test sum(sbuf_cap.dmom) ≈ -(2.0 * n_cap * m_cap_n) * u_cap_n atol = 1.0e-22
            @test sum(sbuf_cap.dE) ≈ -0.5 * 2.0 * n_cap * m_cap_n * sum(abs2, u_cap_n) atol = 1.0e-18

            # 4. SphericalNeutralGrid deposition
            grid_sph = Exo.SphericalNeutralGrid(
                collect(range(1.0, 5.0; length = 9)); ntheta = 4, nphi = 8,
            )
            field_sph = Exo.GriddedNeutralField(
                grid_sph, 1; masses = (Proton.m,), two_way = true,
            )
            fill!(field_sph.n, 1.0e20)
            fill!(field_sph.T, 0.0)
            rec_sph = TP.ExosphereRecorder(field_sph; species = Proton, weight = 1.0)
            mcc_sph = TP.MCCCollision(
                TP.ExosphereBackground(field_sph; species = 1),
                TP.ElasticCollision(TP.ConstantCrossSection(1.0e-14)),
            )
            solve(
                TraceProblem(SA[2.2, 0.3, -0.4, 3.0e4, 0.0, 0.0], (0.0, 1.0e-4), p_nob),
                Boris();
                dt = 1.0e-4, collisions = mcc_sph, seed = 6, recorder = rec_sph,
            )
            @test maximum(abs, Exo.neutral_sources(field_sph).dE) > 0.0

            # 5. GPU (JLBackend) execution with ExosphereRecorder (particle_capacity = 0)
            field_gpu_cpu = Exo.GriddedNeutralField(
                grid_c, 1; masses = (Proton.m,), two_way = true,
            )
            fill!(field_gpu_cpu.n, 1.0e18)
            fill!(field_gpu_cpu.T, 250.0)
            rec_cpu_ref = TP.ExosphereRecorder(field_gpu_cpu; species = Proton, weight = 2.0)

            field_gpu = Exo.GriddedNeutralField(
                grid_c, 1; masses = (Proton.m,), two_way = true,
            )
            fill!(field_gpu.n, 1.0e18)
            fill!(field_gpu.T, 250.0)
            rec_gpu = TP.ExosphereRecorder(field_gpu; species = Proton, weight = 2.0)

            mcc_gpu_ref = TP.MCCCollision(
                TP.ExosphereBackground(field_gpu_cpu; species = 1),
                TP.ElasticCollision(TP.ConstantCrossSection(1.0e-15)),
            )
            mcc_gpu = TP.MCCCollision(
                TP.ExosphereBackground(field_gpu; species = 1),
                TP.ElasticCollision(TP.ConstantCrossSection(1.0e-15)),
            )

            N_g = 64
            xv_g_in = zeros(Float64, N_g, 6)
            xv_g_in[:, 1] .= 0.4
            xv_g_in[:, 4] .= 2.5e4
            xv_g_cpu_out = similar(xv_g_in)
            TP.trace_boris_collisional!(
                xv_g_cpu_out, xv_g_in, p_nob, 1.0e-4, 0.0, 5, mcc_gpu_ref, Boris();
                seed = 55, recorder = rec_cpu_ref,
            )
            xv_g_jl_out = JLArray(zeros(Float64, N_g, 6))
            TP.trace_boris_collisional!(
                xv_g_jl_out, JLArray(xv_g_in), p_nob, 1.0e-4, 0.0, 5, mcc_gpu, Boris();
                seed = 55, recorder = rec_gpu, backend = JLBackend(),
            )
            @test Array(xv_g_jl_out) ≈ xv_g_cpu_out
            @test Exo.neutral_sources(field_gpu).dn ≈ Exo.neutral_sources(field_gpu_cpu).dn
            @test Exo.neutral_sources(field_gpu).dmom ≈ Exo.neutral_sources(field_gpu_cpu).dmom
            @test Exo.neutral_sources(field_gpu).dE ≈ Exo.neutral_sources(field_gpu_cpu).dE

            # 6. Validation errors
            field_1way = Exo.GriddedNeutralField(grid_c, 1; masses = (Proton.m,))
            @test_throws ArgumentError TP.ExosphereRecorder(:invalid)
            @test_throws ArgumentError TP.ExosphereRecorder(field_1way)
            @test_throws ArgumentError TP.ExosphereRecorder(field_el; mass = -1.0)
            @test_throws ArgumentError TP.ExosphereRecorder(field_el; weight = 0.0)
            @test_throws ArgumentError TP.ExosphereRecorder(field_el; default_species = 0)
            @test_throws ArgumentError TP.ExosphereRecorder(field_el; default_species = 2)
            @test_throws ArgumentError TP.trace_boris_collisional!(
                JLArray(zeros(Float64, 4, 6)), JLArray(xv_g_in[1:4, :]), p_nob,
                1.0e-4, 0.0, 1, mcc_cx, Boris();
                recorder = rec_cx, backend = JLBackend(),
            )
            @test_throws ArgumentError TP._adapt_recorder_for_backend(rec_el, _MockNonJLBackend())

            # SoA source buffer bulk sync without scalar indexing (forward compatibility)
            host_soa = (
                dn = zeros(Float64, 4),
                dmom_x = zeros(Float64, 4),
                dmom_y = zeros(Float64, 4),
                dmom_z = zeros(Float64, 4),
                dE = zeros(Float64, 4),
            )
            dev_soa = (
                dn = JLArray([1.0, 2.0, 3.0, 4.0]),
                dmom_x = JLArray([0.1, 0.2, 0.3, 0.4]),
                dmom_y = JLArray([-0.1, -0.2, -0.3, -0.4]),
                dmom_z = JLArray([0.5, 0.6, 0.7, 0.8]),
                dE = JLArray([10.0, 20.0, 30.0, 40.0]),
            )
            ext_exo = Base.get_extension(TP, :TestParticleExosphereExt)
            ext_exo._sync_source_buffers!(host_soa, dev_soa)
            @test host_soa.dn == [1.0, 2.0, 3.0, 4.0]
            @test host_soa.dmom_x == [0.1, 0.2, 0.3, 0.4]
            @test host_soa.dmom_y == [-0.1, -0.2, -0.3, -0.4]
            @test host_soa.dmom_z == [0.5, 0.6, 0.7, 0.8]
            @test host_soa.dE == [10.0, 20.0, 30.0, 40.0]
        end
    end
end

end # module test_exosphere_ext
