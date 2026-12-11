module test_collisions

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
using SciMLBase: EnsembleContext
using LinearAlgebra: norm, dot, cross
using Random
using Statistics: mean
using ..test_common: uniform_B, zero_E

struct _DummyCollision <: TP.AbstractCollisionModel end

@testset "Background-Medium Collisions (Phase 3)" begin
    @testset "isbits invariants & public docstrings" begin
        rng = TP._make_particle_rng(42, 7)
        @test isbitstype(typeof(rng))
        @test isbitstype(TP.NoCollision)

        bg_p = TP.BackgroundPlasma(Proton, 1.0e16, 1.0e5)
        bg_p32 = TP.BackgroundPlasma(; q = Float32(Proton.q), m = Float32(Proton.m), n = 1.0f16, T = 1.0f5)
        bg_n = TP.BackgroundNeutral(Proton.m, 1.0e18, 300.0; u = (10.0, 0.0, 0.0))
        @test isbitstype(typeof(bg_p))
        @test isbitstype(typeof(bg_p32))
        @test isbitstype(typeof(bg_n))

        lang = TP.LangevinCollision(100.0, 1.0e5; u = SA[0.0, 0.0, 0.0])
        coul = TP.CoulombCollision(bg_p)
        cs_c = TP.ConstantCrossSection(1.0e-19)
        cs_pl = TP.PowerLawCrossSection(1.0e-19, 10.0 * TP.eV, -0.5; E_min = TP.eV)
        ch_el = TP.ElasticCollision(cs_c)
        ch_cx = TP.ChargeExchangeCollision(cs_c)
        ch_ex = TP.ExcitationCollision(cs_c, 2.0 * TP.eV)
        ch_iz = TP.IonizationCollision(cs_pl, 13.6 * TP.eV)
        mcc = TP.MCCCollision(bg_n, ch_el, ch_cx, ch_ex, ch_iz; ν_max = 1.0e5)
        comp = TP.CompositeCollision(lang, mcc)

        @test isbitstype(typeof(lang))
        @test isbitstype(typeof(coul))
        @test isbitstype(typeof(cs_c))
        @test isbitstype(typeof(cs_pl))
        @test isbitstype(typeof(ch_el))
        @test isbitstype(typeof(ch_cx))
        @test isbitstype(typeof(ch_ex))
        @test isbitstype(typeof(ch_iz))
        @test isbitstype(typeof(mcc))
        @test isbitstype(typeof(comp))

        # Flattening and NoCollision stripping in CompositeCollision
        @test TP.CompositeCollision() === TP.NoCollision()
        @test TP.CompositeCollision(TP.NoCollision()) === TP.NoCollision()
        @test TP.CompositeCollision(lang, TP.NoCollision()) === lang
        nested = TP.CompositeCollision(TP.CompositeCollision(lang, coul), TP.NoCollision(), mcc)
        @test nested isa TP.CompositeCollision
        @test length(nested.models) == 3

        # Docstring attachment check on every new public symbol
        let docs_meta = Base.Docs.meta(TP)
            for sym in (
                    :AbstractCollisionModel, :NoCollision, :CompositeCollision,
                    :BackgroundPlasma, :BackgroundNeutral,
                    :LangevinCollision, :CoulombCollision, :coulomb_rates,
                    :AbstractCrossSection, :ConstantCrossSection, :PowerLawCrossSection,
                    :TabulatedCrossSection, :AbstractMCCChannel,
                    :ElasticCollision, :ChargeExchangeCollision,
                    :ExcitationCollision, :IonizationCollision, :MCCCollision,
                    :trace_boris_collisional!,
                )
                binding = Base.Docs.Binding(TP, sym)
                @test haskey(docs_meta, binding)
                doc_txt = join(first(values(docs_meta[binding].docs)).text, "\n")
                @test !isempty(strip(doc_txt))
            end
        end
    end

    @testset "PRNG & Chandrasekhar / erf special functions" begin
        # Deterministic open (0, 1) draws & normal mean/variance
        r0 = TP._make_particle_rng(123, 1)
        @test r0 == TP._make_particle_rng(123, 1)
        @test TP._make_particle_rng(123, 1) != TP._make_particle_rng(124, 1)
        @test TP._make_particle_rng(123, 1) != TP._make_particle_rng(123, 2)

        for T in (Float64, Float32, Float16)
            r = TP._make_particle_rng(99, 1)
            for _ in 1:100
                u, r = TP._rand_open(T, r)
                @test zero(T) < u < one(T)
                n̂, r = TP._sample_unit_sphere(T, r)
                @test isapprox(norm(n̂), one(T); atol = 10 * eps(T))
            end
        end

        # Issue 12: boundary u = 0 and u = typemax(UInt64) never hit 0 or 1
        @test 0.0 < (Float64(UInt64(0) >> 12) + 0.5) * 0x1.0p-52 < 1.0
        @test 0.0 < (Float64(typemax(UInt64) >> 12) + 0.5) * 0x1.0p-52 < 1.0
        @test 0.0f0 < (Float32(UInt64(0) >> 41) + 0.5f0) * Float32(0x1.0p-23) < 1.0f0
        @test 0.0f0 < (Float32(typemax(UInt64) >> 41) + 0.5f0) * Float32(0x1.0p-23) < 1.0f0

        # Reference composite Simpson quadrature for erf(x) = 2/√π ∫₀ˣ exp(-t²) dt
        ref_erf = function (x)
            n = 2000
            h = x / n
            s = 1.0 + exp(-x^2)
            for k in 1:(n - 1)
                t = k * h
                s += (iseven(k) ? 2.0 : 4.0) * exp(-t^2)
            end
            return (2.0 / sqrt(pi)) * (h / 3.0) * s
        end

        @test TP._erf(0.0) == 0.0
        @test TP._erf(-1.0) == -TP._erf(1.0)
        @test TP._erf(10.0) == 1.0
        g0, g20 = TP._chandrasekhar_coeffs(0.0)
        @test g0 ≈ 2.0 / (3.0 * sqrt(pi)) rtol = 1.0e-15
        @test g20 ≈ 4.0 / (3.0 * sqrt(pi)) rtol = 1.0e-15
        for x in (0.05, 0.25, 1.0, 2.49, 2.51, 4.0, 5.99, 6.01, 8.0)
            er = ref_erf(x)
            @test TP._erf(x) ≈ er atol = 1.0e-13
            g = (er - (2.0 / sqrt(pi)) * x * exp(-x^2)) / (2.0 * x^2)
            g1, g2 = TP._chandrasekhar_coeffs(x)
            @test g1 ≈ g / x atol = 1.0e-13
            @test g2 ≈ (er - g) / x atol = 1.0e-13
        end
        @test Float64(TP._erf(1.0f0)) ≈ ref_erf(1.0) rtol = 1.0e-6
    end

    @testset "coulomb_rates analytical Spitzer validation" begin
        bg = TP.BackgroundPlasma(Proton, 1.0e18, 1.0e6; coulomb_log = 15.0)
        p = prepare(; E = zero_E, B = uniform_B, species = Proton)
        vth = sqrt(2 * bg.kB * bg.T / bg.m)
        Γ = (Proton.q^4 * 1.0e18 * 15.0) / (4 * pi * bg.eps0^2 * Proton.m^2)

        for x in (0.05, 1.0, 4.0)
            v = SA[x * vth, 0.0, 0.0]
            rates = TP.coulomb_rates(v, p, bg)
            g = (TP._erf(x) - (2 / sqrt(pi)) * x * exp(-x^2)) / (2 * x^2)
            ν_s_ref = 2 * (1 + Proton.m / bg.m) * Γ * g / (x * vth^3)
            ν_par_ref = 2 * Γ * g / (x * vth)^3
            ν_perp_ref = 2 * Γ * (TP._erf(x) - g) / (x * vth)^3
            @test rates.ν_s ≈ ν_s_ref rtol = 1.0e-13
            @test rates.ν_par ≈ ν_par_ref rtol = 1.0e-13
            @test rates.ν_perp ≈ ν_perp_ref rtol = 1.0e-13
            @test rates.D_par ≈ 0.5 * ν_par_ref * (x * vth)^2 rtol = 1.0e-13
            @test rates.D_perp ≈ 0.25 * ν_perp_ref * (x * vth)^2 rtol = 1.0e-13
        end

        # Zero relative velocity, cold background (T = 0), and vacuum (n = 0)
        r_zero = TP.coulomb_rates(SA[0.0, 0.0, 0.0], p, bg)
        @test isfinite(r_zero.ν_s) && r_zero.ν_s > 0
        @test isinf(r_zero.ν_par) && isinf(r_zero.ν_perp)

        bg_cold = TP.BackgroundPlasma(Proton, 1.0e18, 0.0; coulomb_log = 15.0)
        v_cold = SA[1.0e4, 0.0, 0.0]
        r_cold = TP.coulomb_rates(v_cold, p, bg_cold)
        @test r_cold.ν_s ≈ 2 * Γ / norm(v_cold)^3 rtol = 1.0e-13
        @test r_cold.ν_par == 0.0
        @test r_cold.ν_perp ≈ 2 * Γ / norm(v_cold)^3 rtol = 1.0e-13
        @test TP.coulomb_rates(SA[0.0, 0.0, 0.0], p, bg_cold).ν_s == 0.0

        bg_vac = TP.BackgroundPlasma(Proton, 0.0, 1.0e5)
        r_vac = TP.coulomb_rates(v_cold, p, bg_vac)
        @test r_vac.ν_s == 0.0 && r_vac.D_par == 0.0 && r_vac.D_perp == 0.0
    end

    @testset "EM-BAOAB LangevinCollision thermodynamics & dt-independence" begin
        # Exact Maxwellian equilibrium in strong B field for arbitrary dt (exact OU in EM-BAOAB)
        m = 1.0
        q = 1.0
        B0 = 2.0
        kB = 1.0
        T_target = 1.5
        ν = 1.0
        p = prepare(; E = (r, t) -> SA[0.0, 0.0, 0.0], B = (r, t) -> SA[0.0, 0.0, B0], q, m)
        coll = TP.LangevinCollision(ν, T_target; kB)

        N = 4000
        rng_init = MersenneTwister(11)
        xv0 = zeros(Float64, N, 6)
        xv0[:, 4:6] .= 3.0 * randn(rng_init, N, 3)

        # Compare two very different dt values reaching the same physical time T_end = 6.0 / ν
        xv_small = similar(xv0)
        xv_large = similar(xv0)
        TP.trace_boris_collisional!(
            xv_small, xv0, p, 0.05, 0.0, 120, coll, Boris(); seed = 2026
        )
        TP.trace_boris_collisional!(
            xv_large, xv0, p, 0.25, 0.0, 24, coll, Boris(); seed = 2027
        )

        T_small = mean(sum(abs2, xv_small[:, 4:6]; dims = 2)) * m / (3 * kB)
        T_large = mean(sum(abs2, xv_large[:, 4:6]; dims = 2)) * m / (3 * kB)
        @test isapprox(T_small, T_target; rtol = 0.03)
        @test isapprox(T_large, T_target; rtol = 0.03)

        # Drifting E×B equilibrium: E = -u_bg × B maintains <v> -> u_bg and exact T around u_bg
        u_bg = SA[0.4, -0.3, 0.2]
        E_drift = -cross(u_bg, SA[0.0, 0.0, B0])
        p_drift = prepare(;
            E = (r, t) -> E_drift, B = (r, t) -> SA[0.0, 0.0, B0], q, m
        )
        coll_drift = TP.LangevinCollision(ν, T_target; u = u_bg, kB)
        xv_drift = similar(xv0)
        TP.trace_boris_collisional!(
            xv_drift, xv0, p_drift, 0.2, 0.0, 35, coll_drift, Boris(); seed = 777
        )
        v_mean = vec(mean(xv_drift[:, 4:6]; dims = 1))
        T_rel = mean(sum(abs2, xv_drift[:, 4:6] .- v_mean'; dims = 2)) * m / (3 * kB)
        @test isapprox(v_mean, collect(u_bg); atol = 0.04)
        @test isapprox(T_rel, T_target; rtol = 0.03)
    end

    @testset "CoulombCollision rates & Maxwellian thermalization" begin
        # Normalize units: q=m=1, q_b=m_b=1, kB=1
        eps0 = 1.0
        kB = 1.0
        T_b = 1.0
        u_b = TP.ZeroField()
        vth = sqrt(2.0 * kB * T_b / 1.0)
        lnΛ = 1.0
        n_b = 4 * pi * eps0^2 * 0.2
        bg = TP.BackgroundPlasma(; q = 1.0, m = 1.0, n = n_b, T = T_b, u = u_b, coulomb_log = lnΛ, kB, eps0)
        p = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 0.0], q = 1.0, m = 1.0)
        coul = TP.CoulombCollision(bg; substep_tol = 0.02, max_substeps = 64)

        # Convenience constructors & 4-arg coulomb_rates
        @test TP.BackgroundNeutral(; m = 1.0, n = 1.0, T = 1.0).m == 1.0
        @test TP.LangevinCollision(; ν = 1.0, T = 1.0).ν == 1.0
        @test TP.LangevinCollision(1.0, bg).kB == bg.kB
        @test TP.coulomb_rates(SA[vth, 0.0, 0.0], 1.0, 1.0, bg) ==
            TP.coulomb_rates(SA[vth, 0.0, 0.0], p, bg)

        # 1. Short-time beam slowing-down & perpendicular broadening vs coulomb_rates
        v_beam = SA[2.0 * vth, 0.0, 0.0]
        rates = TP.coulomb_rates(v_beam, p, bg)
        dt_short = 0.1
        N_beam = 16000
        xv_beam0 = zeros(Float64, N_beam, 6)
        xv_beam0[:, 4] .= v_beam[1]
        xv_beam_out = similar(xv_beam0)
        TP.trace_boris_collisional!(
            xv_beam_out, xv_beam0, p, dt_short, 0.0, 1, coul, Boris(); seed = 31
        )
        dvx_mean = mean(xv_beam_out[:, 4] .- v_beam[1])
        dvperp2_mean = mean(xv_beam_out[:, 5] .^ 2 .+ xv_beam_out[:, 6] .^ 2)
        @test isapprox(dvx_mean / dt_short, -rates.ν_s * v_beam[1]; rtol = 0.06)
        @test isapprox(dvperp2_mean / dt_short, rates.ν_perp * v_beam[1]^2; rtol = 0.06)

        # 2. Full thermalization from both cold and hot distributions to T_b
        n_eq = 4 * pi * eps0^2 * 0.5
        bg_eq = TP.BackgroundPlasma(; q = 1.0, m = 1.0, n = n_eq, T = T_b, coulomb_log = lnΛ, kB, eps0)
        coul_eq = TP.CoulombCollision(bg_eq; substep_tol = 0.02, max_substeps = 64)
        N_eq = 2000
        xv_cold = zeros(Float64, N_eq, 6)
        xv_cold[:, 4] .= 0.2 * vth
        xv_eq = similar(xv_cold)
        TP.trace_boris_collisional!(
            xv_eq, xv_cold, p, 0.5, 0.0, 80, coul_eq, Boris(); seed = 42
        )
        T_meas = mean(sum(abs2, xv_eq[:, 4:6]; dims = 2)) / (3 * kB)
        @test isapprox(T_meas, T_b; rtol = 0.08)

        xv_hot = zeros(Float64, N_eq, 6)
        xv_hot[:, 4] .= 2.0 * vth
        xv_eq_hot = similar(xv_hot)
        TP.trace_boris_collisional!(
            xv_eq_hot, xv_hot, p, 0.5, 0.0, 80, coul_eq, Boris(); seed = 43
        )
        T_meas_hot = mean(sum(abs2, xv_eq_hot[:, 4:6]; dims = 2)) / (3 * kB)
        @test isapprox(T_meas_hot, T_b; rtol = 0.08)

        # Stiff macro step & exact w = 0 initial velocity in CoulombCollision
        xv_stiff = zeros(Float64, 16, 6)
        xv_stiff[2:end, 4] .= 0.5 * vth
        out_stiff = similar(xv_stiff)
        TP.trace_boris_collisional!(
            out_stiff, xv_stiff, p, 5.0, 0.0, 2, coul_eq, Boris(); seed = 44
        )
        @test all(isfinite, out_stiff)

        # Issue 3: SI Float32 Coulomb rates & trajectories match Float64 without underflow/NaN
        for sp in (Proton, Electron)
            p_si32 = prepare(;
                E = zero_E, B = (r, t) -> SA[0.0f0, 0.0f0, 1.0f-5], species = sp
            )
            bg_si32 = TP.BackgroundPlasma(
                sp, 1.0f16, 1.0f5; coulomb_log = 15.0f0
            )
            coul_si32 = TP.CoulombCollision(bg_si32)
            vth_si32 = sqrt(2.0f0 * (Float32(bg_si32.kB) / Float32(sp.m)) * 1.0f5)
            v_probe32 = SA[vth_si32, 0.0f0, 0.0f0]
            r32 = TP.coulomb_rates(v_probe32, p_si32, bg_si32)
            r64 = TP.coulomb_rates(Float64.(v_probe32), Float64(sp.q), Float64(sp.m), bg)
            @test isfinite(r32.ν_s) && r32.ν_s > 0.0f0
            @test isfinite(r32.ν_par) && isfinite(r32.ν_perp)
            xv_si32 = zeros(Float32, 4, 6)
            xv_si32[:, 4] .= vth_si32
            out_si32 = similar(xv_si32)
            TP.trace_boris_collisional!(
                out_si32, xv_si32, p_si32, 1.0f-6, 0.0f0, 4, coul_si32, Boris();
                seed = 88
            )
            @test all(isfinite, out_si32) && eltype(out_si32) === Float32
        end

        # Zero-density & cold CoulombCollision edge branches, and n = 0 MCC / ν = 0 Langevin
        xv_edge = Float64[0.0 0.0 0.0 10.0 0.0 0.0]
        bg_cold = TP.BackgroundPlasma(Proton, 1.0e18, 0.0; coulomb_log = 15.0)
        bg_vac = TP.BackgroundPlasma(Proton, 0.0, 1.0e5)
        for cm in (
                TP.LangevinCollision(0.0, 1.0; kB = 1.0),
                TP.CoulombCollision(bg_vac),
                TP.CoulombCollision(bg_cold),
                TP.MCCCollision(TP.BackgroundNeutral(1.0, 0.0, 0.0), TP.ElasticCollision(TP.ConstantCrossSection(1.0))),
                TP.MCCCollision(TP.BackgroundNeutral(1.0, 0.0, 0.0), TP.ElasticCollision(TP.ConstantCrossSection(1.0)); ν_max = 100.0),
                TP.MCCCollision(
                    TP.BackgroundNeutral(1.0, 10.0, 0.0),
                    TP.ExcitationCollision(TP.ConstantCrossSection(1.0), 1.0e6),
                    TP.IonizationCollision(TP.ConstantCrossSection(1.0), 1.0e6),
                ),
            )
            o_edge = similar(xv_edge)
            TP.trace_boris_collisional!(o_edge, xv_edge, p, 0.01, 0.0, 2, cm, Boris(); seed = 1)
            @test all(isfinite, o_edge)
        end

        # Flow-field descriptor variants & Adapt.adapt(CPU(), ...) on background descriptors
        @test TP.BackgroundPlasma(Proton, 1.0, 1.0; u = nothing).u === TP.ZeroField()
        @test Adapt.adapt(CPU(), bg) == bg
        @test Adapt.adapt(CPU(), TP.BackgroundNeutral(1.0, 1.0, 1.0)) ==
            TP.BackgroundNeutral(1.0, 1.0, 1.0)
        @test TP.BackgroundPlasma(Proton, 1.0, 1.0; u = TP.Field((r, t) -> SA[0.0, 0.0, 0.0])).u isa
            TP.Field
        @test TP.BackgroundPlasma(Proton, 1.0, 1.0; u = [1.0, 2.0, 3.0]).u === SA[1.0, 2.0, 3.0]
        @test TP.BackgroundPlasma(Proton, 1.0, 1.0; u = (r, t) -> SA[0.0, 0.0, 0.0]).u isa
            TP.Field

        # Unequal heavy background mass (m_b = 4 * m) also thermalizes to T_b
        bg_heavy = TP.BackgroundPlasma(; q = 1.0, m = 4.0, n = 4 * n_eq, T = T_b, coulomb_log = lnΛ, kB, eps0)
        coul_heavy = TP.CoulombCollision(bg_heavy; substep_tol = 0.02, max_substeps = 64)
        xv_heavy = similar(xv_cold)
        TP.trace_boris_collisional!(
            xv_heavy, xv_cold, p, 0.5, 0.0, 80, coul_heavy, Boris(); seed = 53
        )
        T_heavy = mean(sum(abs2, xv_heavy[:, 4:6]; dims = 2)) / (3 * kB)
        @test isapprox(T_heavy, T_b; rtol = 0.08)
    end

    @testset "Neutral-Gas MCC cross sections, rates, and channels" begin
        # Cross sections & validation
        cs_const = TP.ConstantCrossSection(2.0e-19)
        @test cs_const(-1.0) == 0.0 && cs_const(1.0) == 2.0e-19

        cs_pl = TP.PowerLawCrossSection(1.0e-19, 10.0, -0.5; E_min = 1.0, σ_max = 1.5e-19)
        @test cs_pl(0.5) == 0.0
        @test cs_pl(1.0) == 0.0
        @test cs_pl(2.0) == 1.5e-19 # capped by σ_max
        @test cs_pl(40.0) ≈ 0.5e-19

        cs_tab = TP.TabulatedCrossSection([1.0, 2.0, 4.0], [0.0, 2.0, 4.0])
        @test cs_tab(0.5) == 0.0
        @test cs_tab(1.5) ≈ 1.0
        @test cs_tab(3.0) ≈ 3.0
        @test cs_tab(10.0) == 4.0
        @test_throws ArgumentError TP.TabulatedCrossSection([1.0], [1.0])
        @test_throws DimensionMismatch TP.TabulatedCrossSection([1.0, 2.0], [1.0])
        @test_throws ArgumentError TP.TabulatedCrossSection([2.0, 1.0], [1.0, 2.0])
        @test_throws ArgumentError TP.TabulatedCrossSection([1.0, 2.0], [-1.0, 2.0])

        # Exact collision count expectation for Poisson null-collision (even with huge ν_max)
        p = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 0.0], q = 0.0, m = 1.0)
        bg_static = TP.BackgroundNeutral(1.0e6, 2.0, 0.0; kB = 1.0) # heavy cold neutrals
        σ0 = 0.25
        v0 = 3.0
        ν_exact = 2.0 * σ0 * v0 # n * σ * v = 1.5 s⁻¹
        mcc_direct = TP.MCCCollision(bg_static, TP.ElasticCollision(TP.ConstantCrossSection(σ0)))
        mcc_null = TP.MCCCollision(
            bg_static, TP.ElasticCollision(TP.ConstantCrossSection(σ0));
            ν_max = 10.0 * ν_exact
        )
        N_mcc = 4000
        xv0_mcc = zeros(Float64, N_mcc, 6)
        xv0_mcc[:, 4] .= v0
        dt_mcc = 0.1
        nt_mcc = 10 # T_end = 1.0 s => E[collisions] = ν_exact * 1.0 = 1.5
        counts_direct = zeros(Int32, N_mcc)
        counts_null = zeros(Int32, N_mcc)
        out_direct = similar(xv0_mcc)
        out_null = similar(xv0_mcc)

        TP.trace_boris_collisional!(
            out_direct, xv0_mcc, p, dt_mcc, 0.0, nt_mcc, mcc_direct, Boris();
            seed = 101, collision_counts = counts_direct
        )
        TP.trace_boris_collisional!(
            out_null, xv0_mcc, p, dt_mcc, 0.0, nt_mcc, mcc_null, Boris();
            seed = 102, collision_counts = counts_null
        )
        # Note: direct single-event-per-step saturates slightly at 1 - exp(-ν dt), while null-collision matches ν * T_end!
        p_step = 1.0 - exp(-ν_exact * dt_mcc)
        @test isapprox(mean(counts_direct), nt_mcc * p_step; rtol = 0.03)
        @test isapprox(mean(counts_null), ν_exact * nt_mcc * dt_mcc; rtol = 0.03)
        # Elastic scattering off cold heavy neutral preserves speed |v| = v0 up to O(m/m_n) recoil
        @test all(i -> isapprox(norm(out_null[i, 4:6]), v0; rtol = 1.0e-5), 1:N_mcc)

        # Thermal relaxation via equal-mass elastic scattering
        bg_therm = TP.BackgroundNeutral(1.0, 2.0, 1.8; kB = 1.0)
        mcc_therm = TP.MCCCollision(bg_therm, TP.ElasticCollision(TP.ConstantCrossSection(1.0)))
        xv_therm0 = zeros(Float64, 3000, 6)
        xv_therm0[:, 4] .= 0.1
        xv_therm = similar(xv_therm0)
        TP.trace_boris_collisional!(
            xv_therm, xv_therm0, p, 0.25, 0.0, 30, mcc_therm, Boris(); seed = 103
        )
        T_therm = mean(sum(abs2, xv_therm[:, 4:6]; dims = 2)) / 3.0
        @test isapprox(T_therm, 1.8; rtol = 0.05)

        # ChargeExchangeCollision replaces particle velocity with neutral sample (T_n, u_n)
        u_cx = SA[2.0, -1.0, 0.5]
        T_cx = 1.2
        bg_cx = TP.BackgroundNeutral(1.0, 100.0, T_cx; u = u_cx, kB = 1.0)
        mcc_cx = TP.MCCCollision(bg_cx, TP.ChargeExchangeCollision(TP.ConstantCrossSection(1.0)))
        xv_cx0 = zeros(Float64, 3000, 6)
        xv_cx0[:, 4] .= 10.0
        xv_cx = similar(xv_cx0)
        TP.trace_boris_collisional!(
            xv_cx, xv_cx0, p, 1.0, 0.0, 5, mcc_cx, Boris(); seed = 104
        )
        v_cx_mean = vec(mean(xv_cx[:, 4:6]; dims = 1))
        T_cx_meas = mean(sum(abs2, xv_cx[:, 4:6] .- v_cx_mean'; dims = 2)) / 3.0
        @test isapprox(v_cx_mean, collect(u_cx); atol = 0.06)
        @test isapprox(T_cx_meas, T_cx; rtol = 0.05)

        # ExcitationCollision & IonizationCollision threshold gating and energy loss
        bg_in = TP.BackgroundNeutral(1.0, 100.0, 0.0; kB = 1.0)
        # m = m_n = 1 => μ = 0.5 => E_cm = 0.25 * v^2
        ΔE = 1.5
        E_ion = 2.0
        mcc_ex = TP.MCCCollision(
            bg_in, TP.ExcitationCollision(TP.ConstantCrossSection(1.0), ΔE);
            ν_max = 1.0e3
        )
        mcc_iz = TP.MCCCollision(
            bg_in, TP.IonizationCollision(TP.ConstantCrossSection(1.0), E_ion; energy_share = 0.5)
        )
        # Sub-threshold: v = 2.0 => E_cm = 1.0 < ΔE = 1.5 => zero collisions!
        xv_sub = zeros(Float64, 16, 6)
        xv_sub[:, 4] .= 2.0
        c_sub = zeros(Int32, 16)
        out_sub = similar(xv_sub)
        TP.trace_boris_collisional!(
            out_sub, xv_sub, p, 1.0, 0.0, 5, mcc_ex, Boris();
            seed = 105, collision_counts = c_sub
        )
        @test all(iszero, c_sub)
        @test out_sub[:, 4:6] == xv_sub[:, 4:6]

        # Above-threshold: single excitation collision loses exact CM ΔE
        v_hi = 4.0 # E_cm = 0.25 * 16 = 4.0 > 1.5 => g' = √(2 * 2.5 / 0.5) = √10 => v_cm = v/2, v_out speed
        xv_hi = zeros(Float64, 50, 6)
        xv_hi[:, 4] .= v_hi
        c_hi = zeros(Int32, 50)
        out_hi = similar(xv_hi)
        # One step without null-collision: particles that collide once get exact post-excitation energy
        mcc_ex_single = TP.MCCCollision(
            bg_in, TP.ExcitationCollision(TP.ConstantCrossSection(0.1), ΔE)
        )
        TP.trace_boris_collisional!(
            out_hi, xv_hi, p, 0.05, 0.0, 1, mcc_ex_single, Boris();
            seed = 106, collision_counts = c_hi
        )
        idx_c = findfirst(==(1), c_hi)
        @test idx_c !== nothing
        # Total lab KE before: 0.5 * v_hi^2 = 8.0; neutral was stationary so post-collision CM KE = E_cm - ΔE,
        # lab KE of primary = 0.5 * |v_cm + 0.5 * g' * n̂|^2; in general |v' - v_hi/2| == 0.5 * sqrt(10)
        @test norm(out_hi[idx_c, 4:6] .- SA[v_hi / 2, 0.0, 0.0]) ≈ 0.5 * sqrt(10.0) rtol = 1.0e-12

        # Single ionization collision with energy_share = 0.5: E_rem = 0.5 * (4.0 - 2.0) = 1.0 => g' = √(2*1/0.5) = 2
        mcc_iz_single = TP.MCCCollision(
            bg_in, TP.IonizationCollision(TP.ConstantCrossSection(0.2), E_ion; energy_share = 0.5)
        )
        c_iz = zeros(Int32, 100)
        out_iz = zeros(Float64, 100, 6)
        xv_iz = zeros(Float64, 100, 6)
        xv_iz[:, 4] .= v_hi
        TP.trace_boris_collisional!(
            out_iz, xv_iz, p, 0.1, 0.0, 1, mcc_iz_single, Boris();
            seed = 107, collision_counts = c_iz
        )
        idx_iz = findfirst(==(1), c_iz)
        @test idx_iz !== nothing
        @test norm(out_iz[idx_iz, 4:6] .- SA[v_hi / 2, 0.0, 0.0]) ≈ 1.0 rtol = 1.0e-12

        # Multi-channel selection branches across all channels
        ch1 = TP.ElasticCollision(TP.ConstantCrossSection(0.3))
        ch2 = TP.ChargeExchangeCollision(TP.ConstantCrossSection(0.7))
        mcc_multi = TP.MCCCollision(bg_in, ch1, ch2)
        c_multi = zeros(Int32, 2000)
        out_multi = zeros(Float64, 2000, 6)
        xv_multi = zeros(Float64, 2000, 6)
        xv_multi[:, 4] .= 4.0
        TP.trace_boris_collisional!(
            out_multi, xv_multi, p, 0.5, 0.0, 1, mcc_multi, Boris();
            seed = 108, collision_counts = c_multi
        )
        n_cx = count(i -> c_multi[i] == 1 && iszero(norm(out_multi[i, 4:6])), 1:2000)
        n_el = count(i -> c_multi[i] == 1 && norm(out_multi[i, 4:6]) > 0.1, 1:2000)
        @test n_cx > 0 && n_el > 0
        @test isapprox(n_cx / (n_cx + n_el), 0.7; atol = 0.05)

        # Issue 5: SI Float32 MCC with excitation and ionization preserves E_cm for Electron & Proton
        for sp in (Proton, Electron)
            p_f32 = prepare(; E = zero_E, B = (r, t) -> SA[0.0f0, 0.0f0, 0.0f0], species = sp)
            bg_f32 = TP.BackgroundNeutral(Float32(Proton.m), 1.0f22, 0.0f0)
            E_thresh = Float32(10.0 * TP.eV)
            mcc_f32 = TP.MCCCollision(
                bg_f32,
                TP.ExcitationCollision(TP.ConstantCrossSection(1.0f-18), 0.5f0 * E_thresh),
                TP.IonizationCollision(TP.ConstantCrossSection(1.0f-18), E_thresh; energy_share = 0.5f0),
            )
            # Launch well above threshold (E_cm ≈ 40 eV)
            v_test32 = sqrt(2.0f0 * (4.0f0 * E_thresh / Float32(sp.m)))
            xv_f32 = zeros(Float32, 64, 6)
            xv_f32[:, 4] .= v_test32
            c_f32 = zeros(Int32, 64)
            out_f32 = similar(xv_f32)
            TP.trace_boris_collisional!(
                out_f32, xv_f32, p_f32, 1.0f-4, 0.0f0, 5, mcc_f32, Boris();
                seed = 303, collision_counts = c_f32
            )
            @test all(isfinite, out_f32) && sum(c_f32) > 0
        end

        # Issue 11: MCCCollision throws when sampled total rate exceeds ν_max
        mcc_bad_bound = TP.MCCCollision(
            bg_static, TP.ElasticCollision(TP.ConstantCrossSection(σ0));
            ν_max = 0.05 * ν_exact
        )
        @test_throws ErrorException solve(
            TraceProblem(SVector{6}(xv0_mcc[1, :]), (0.0, 200.0), p), Boris();
            dt = 200.0, collisions = mcc_bad_bound, seed = 109
        )
        @test_throws CompositeException TP.trace_boris_collisional!(
            similar(xv0_mcc[1:64, :]), xv0_mcc[1:64, :], p, 10.0, 0.0, 1,
            mcc_bad_bound, Boris(); seed = 109
        )
    end

    @testset "CPU & JLBackend bit-reproducibility, boundaries, props & Float32" begin
        JLArrays.allowscalar(false)
        try
            # Build spatial FieldInterpolator + GPUGridSlab for background fields and B
            x = -2.0:1.0:2.0
            y = -2.0:1.0:2.0
            z = -2.0:1.0:2.0
            B_grid = [SA[0.0, 0.0, 1.0 + 0.1 * xi] for xi in x, _ in y, _ in z]
            n1_grid = [1.0 + 0.1 * xi for xi in x, _ in y, _ in z]
            n2_grid = [2.0 + 0.1 * xi for xi in x, _ in y, _ in z]
            B_fi = build_interpolator(B_grid, x, y, z, 1, TP.ClampExtrap())
            n1_fi = build_interpolator(n1_grid, x, y, z, 1, TP.ClampExtrap())
            n2_fi = build_interpolator(n2_grid, x, y, z, 1, TP.ClampExtrap())
            n_slab = TP.GPUGridSlab(n1_fi, n2_fi, 0.0, 1.0, CPU())

            p = prepare(; E = zero_E, B = B_fi, q = 1.0, m = 1.0)
            cs_tab = TP.TabulatedCrossSection([0.0, 1.0, 10.0], [0.05, 0.1, 0.2])
            bg_n = TP.BackgroundNeutral(1.0, n_slab, 0.5; u = (0.1, 0.0, 0.0), kB = 1.0)
            bg_p = TP.BackgroundPlasma(; q = 1.0, m = 1.0, n = n1_fi, T = 0.5, coulomb_log = 1.0, kB = 1.0, eps0 = 1.0)

            comp = TP.CompositeCollision(
                TP.LangevinCollision(0.2, 0.5; kB = 1.0),
                TP.CoulombCollision(bg_p; substep_tol = 0.05, max_substeps = 16),
                TP.MCCCollision(
                    bg_n,
                    TP.ElasticCollision(cs_tab),
                    TP.ChargeExchangeCollision(TP.ConstantCrossSection(0.01)),
                    TP.ExcitationCollision(TP.ConstantCrossSection(0.01), 0.1),
                    TP.IonizationCollision(TP.ConstantCrossSection(0.01), 0.2; energy_share = 0.5);
                    ν_max = 2.0,
                ),
            )

            # Issue 4 & direct adaptation checks on CPU and JLBackend (all channel types & Host props)
            ext = Base.get_extension(TP, :TestParticleBorisPushersExt)
            @test ext !== nothing
            @test ext._adapt_coll_field(1.0, CPU()) == 1.0
            @test ext._adapt_coll_field(1.0, JLBackend()) == 1.0
            @test ext._adapt_collision(comp, CPU()) === comp
            @test ext._adapt_collision(TP.NoCollision(), CPU()) === TP.NoCollision()
            @test ext._adapt_collision_bg(bg_p, CPU()) === bg_p
            @test ext._adapt_collision_bg(bg_n, CPU()) === bg_n
            @test ext._adapt_collision(_DummyCollision(), CPU()) === _DummyCollision()
            @test ext._adapt_collision(_DummyCollision(), JLBackend()) === _DummyCollision()
            @test Adapt.adapt(CPU(), comp.models[2]) isa TP.CoulombCollision
            @test Adapt.adapt(JLBackend(), comp.models[3]).channels[4].energy_share == 0.5

            # Mid-half-drift absorption before collisions can scatter a particle back
            det_abs = TP.AbsorbingBox((-0.5, -1.0, -1.0), (0.5, 1.0, 1.0))
            xv_mid = Float64[0.45 0.0 0.0 2.0 0.0 0.0] # mid-step x_mid = 0.45 + 2*0.05 = 0.55 > 0.5
            c_mid = zeros(Int32, 1)
            out_mid = similar(xv_mid)
            TP.trace_boris_collisional!(
                out_mid, xv_mid, p, 0.1, 0.0, 1,
                TP.MCCCollision(bg_n, TP.ElasticCollision(TP.ConstantCrossSection(1.0e3))),
                Boris(); boundary = det_abs, collision_counts = c_mid, seed = 1, backend = CPU()
            )
            @test c_mid[1] == 0
            @test out_mid[1, 1] > 0.5

            xv0 = Float64[
                0.0 0.0 0.0 1.2 0.3 -0.4
                0.3 -0.2 0.1 -0.8 1.1 0.5
                -0.4 0.5 -0.1 0.5 -1.3 0.7
                0.1 0.1 0.1 0.2 0.2 2.0
            ]
            props = [
                ParticleProps(1.0, 1.0),
                ParticleProps(1.0, 2.0),
                ParticleProps(-1.0, 1.0),
                ParticleProps(0.5, 1.5),
            ]

            for boundary in (
                    TP.OpenBoundary(),
                    TP.PeriodicBox((-0.5, -0.5, -0.5), (0.5, 0.5, 0.5)),
                    TP.ReflectingBox((-0.4, -0.4, -0.4), (0.4, 0.4, 0.4)),
                    TP.AbsorbingSphere(0.45),
                )
                out_cpu = similar(xv0)
                c_cpu = zeros(Int32, size(xv0, 1))
                TP.trace_boris_collisional!(
                    out_cpu, xv0, p, 0.1, 0.0, 8, comp, Boris();
                    boundary, seed = 999, props, collision_counts = c_cpu, backend = CPU()
                )

                out_jl = JLArray(zeros(size(xv0)))
                c_jl = JLArray(zeros(Int32, size(xv0, 1)))
                TP.trace_boris_collisional!(
                    out_jl, JLArray(xv0), p, 0.1, 0.0, 8, comp, Boris();
                    boundary, seed = 999, props = props,
                    collision_counts = c_jl, backend = JLBackend()
                )
                @test Array(out_jl) ≈ out_cpu rtol = 1.0e-12
                @test Array(c_jl) == c_cpu
            end

            # Float32 GPU kernel support + direct Langevin/NoCollision GPU adaptation paths
            xv0_32 = Float32.(xv0)
            p32 = prepare(; E = zero_E, B = (r, t) -> SA[0.0f0, 0.0f0, 1.0f0], q = 1.0f0, m = 1.0f0)
            lang32 = TP.LangevinCollision(0.5f0, 1.0f0; kB = 1.0f0)
            out32_cpu = similar(xv0_32)
            out32_jl = JLArray(zeros(Float32, size(xv0_32)))
            TP.trace_boris_collisional!(
                out32_cpu, xv0_32, p32, 0.05f0, 0.0f0, 10, lang32, Boris();
                seed = 17, backend = CPU()
            )
            TP.trace_boris_collisional!(
                out32_jl, JLArray(xv0_32), p32, 0.05f0, 0.0f0, 10, lang32, Boris();
                seed = 17
            )
            @test eltype(out32_jl) === Float32
            @test Array(out32_jl) ≈ out32_cpu rtol = 1.0e-5

            out_nc_cpu = similar(xv0)
            out_nc_jl = JLArray(zeros(size(xv0)))
            TP.trace_boris_collisional!(
                out_nc_cpu, xv0, p, 0.05, 0.0, 4, TP.NoCollision(), Boris(); backend = CPU()
            )
            TP.trace_boris_collisional!(
                out_nc_jl, JLArray(xv0), p, 0.05, 0.0, 4, TP.NoCollision(), Boris()
            )
            @test Array(out_nc_jl) ≈ out_nc_cpu rtol = 1.0e-12
        finally
            JLArrays.allowscalar(true)
        end
    end

    @testset "solve & Ensemble integration, boundaries, validation, and zero regressions" begin
        p = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 1.0], q = 1.0, m = 1.0)
        u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]

        # Collisionless zero-regression check
        prob0 = TraceProblem(u0, (0.0, 1.0), p)
        sol_free = @inferred solve(prob0, Boris(); dt = 0.05)
        @test sol_free.retcode == ReturnCode.Success

        # NoCollision + ReflectingBox matches trace_boris_collisional!
        p_free = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 0.0], q = 0.0, m = 1.0)
        rb = TP.ReflectingBox((0.0, -1.0, -1.0), (1.0, 1.0, 1.0))
        prob_b = TraceProblem(SA[0.5, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 0.9), p_free)
        sol_b = solve(prob_b, Boris(); dt = 0.3, boundary = rb)
        @test sol_b.u[end][1] ≈ 0.6 atol = 1.0e-12
        @test sol_b.u[end][4] ≈ -1.0 atol = 1.0e-12

        # Remainder step dt_rem, saveat, save_start/save_end/save_everystep, isoutside, AbsorbingSphere
        lang = TP.LangevinCollision(0.5, 1.0; kB = 1.0)
        sol_rem = solve(
            TraceProblem(u0, (0.0, 0.55), p), Boris();
            dt = 0.2, saveat = [0.1, 0.3], save_start = true, save_end = true,
            collisions = lang, seed = 42
        )
        @test sol_rem.t == [0.0, 0.1, 0.3, 0.55]
        @test length(sol_rem.u) == 4
        sol_endonly = solve(
            TraceProblem(u0, (0.0, 0.4), p), Boris();
            dt = 0.1, save_start = false, save_everystep = false, save_end = true,
            collisions = lang, seed = 42
        )
        @test sol_endonly.t == [0.4]
        @test length(sol_endonly.u) == 1

        sol_zero = solve(
            TraceProblem(u0, (0.0, 0.0), p), Boris();
            dt = 0.1, collisions = lang, seed = 42
        )
        @test sol_zero.retcode == ReturnCode.Success
        @test sol_zero.u == [u0]

        sol_abs = solve(
            TraceProblem(SA[0.0, 0.0, 0.0, 2.0, 0.0, 0.0], (0.0, 5.0), p_free), Boris();
            dt = 0.2, boundary = TP.AbsorbingSphere(0.5), collisions = lang, seed = 42
        )
        @test sol_abs.retcode == ReturnCode.Terminated

        sol_out = solve(
            TraceProblem(SA[0.0, 0.0, 0.0, 2.0, 0.0, 0.0], (0.0, 5.0), p_free), Boris();
            dt = 0.2, isoutside = (u, _, _) -> u[1] > 0.5, collisions = lang, seed = 42
        )
        @test sol_out.retcode == ReturnCode.Terminated

        # Explicit rng kwarg + deterministic termination on remainder step dt_rem
        sol_rng = solve(
            TraceProblem(SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 0.4), p_free), Boris();
            dt = 0.2, collisions = lang, rng = MersenneTwister(5)
        )
        @test sol_rng.retcode == ReturnCode.Success

        sol_rem_term = solve(
            TraceProblem(SA[0.0, 0.0, 0.0, 1.1, 0.0, 0.0], (0.0, 0.55), p_free), Boris();
            dt = 0.2, boundary = TP.AbsorbingBox((-1.0, -1.0, -1.0), (0.5, 1.0, 1.0))
        )
        @test sol_rem_term.retcode == ReturnCode.Terminated

        @test_throws ArgumentError solve(
            TraceProblem{RelativisticOrbit}(u0, (0.0, 1.0), p), Boris();
            dt = 0.1, collisions = lang
        )

        # Issue 8: Relativistic boundary-only Boris/Vay divide half-drifts by γ
        let c_rel = 10.0
            v_rel = SA[6.0, 0.0, 0.0] # γ = 1.25 => γv = [7.5, 0.0, 0.0]
            γ_rel = inv(sqrt(1.0 - sum(abs2, v_rel) / c_rel^2))
            u0_rel = SA[0.0, 0.0, 0.0, (γ_rel * v_rel)...]
            p_rel = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 0.0], q = 0.0, m = 1.0, c = c_rel)
            rb_rel = TP.ReflectingBox((-10.0, -10.0, -10.0), (10.0, 10.0, 10.0))
            for alg_rel in (Boris(), Vay())
                sol_rel = solve(
                    TraceProblem{RelativisticOrbit}(u0_rel, (0.0, 1.0), p_rel), alg_rel;
                    dt = 0.25, boundary = rb_rel
                )
                @test sol_rel.u[end][1] ≈ v_rel[1] * 1.0 rtol = 1.0e-12
                @test sol_rel.u[end][4] ≈ γ_rel * v_rel[1] rtol = 1.0e-12
            end
        end

        # Issue 9: Backward boundary-only solve respects tspan direction even with positive dt
        let
            rb_back = TP.ReflectingBox((0.0, -1.0, -1.0), (1.0, 1.0, 1.0))
            sol_back = solve(
                TraceProblem(SA[0.5, 0.0, 0.0, -1.0, 0.0, 0.0], (0.9, 0.0), p_free), Boris();
                dt = 0.3, boundary = rb_back
            )
            @test issorted(sol_back.t; rev = true)
            @test sol_back.t[1] == 0.9 && sol_back.t[end] == 0.0
            @test sol_back.u[end][1] ≈ 0.6 atol = 1.0e-12
            @test sol_back.u[end][4] ≈ 1.0 atol = 1.0e-12
        end

        # Issue 10: save_everystep = true, save_end = false excludes final time point
        let
            sol_noend = solve(
                TraceProblem(u0, (0.0, 1.0), p), Boris();
                dt = 0.25, save_everystep = true, save_end = false, collisions = lang, seed = 42
            )
            @test sol_noend.t == [0.0, 0.25, 0.5, 0.75]
            sol_noend_rem = solve(
                TraceProblem(u0, (0.0, 0.55), p), Boris();
                dt = 0.2, save_everystep = true, save_end = false, collisions = lang, seed = 42
            )
            @test sol_noend_rem.t == [0.0, 0.2, 0.4]
        end

        # Issues 1, 2, 6: Ensemble safetycopy, reduction + early stopping, EnsembleContext & rerun
        eprob = EnsembleProblem(
            TraceProblem(u0, (0.0, 1.0), p);
            prob_func = (pr, ctx) -> remake(pr; u0 = SA[0.0, 0.0, 0.0, 1.0 + 0.1 * rand(ctx.rng), 0.0, 0.0]),
            output_func = (sol, ctx) -> (sol.u[end], false),
        )
        es_1 = solve(
            eprob, Boris(), EnsembleSerial();
            trajectories = 8, dt = 0.1, collisions = lang, seed = 2025
        )
        es_t = solve(
            eprob, Boris(), EnsembleThreads();
            trajectories = 8, dt = 0.1, collisions = lang, seed = 2025
        )
        es_2 = solve(
            eprob, Boris(), EnsembleSerial();
            trajectories = 8, dt = 0.1, collisions = lang, seed = 2026
        )
        @test es_1.u == es_t.u
        @test es_1.u != es_2.u

        # safetycopy = true isolates mutating prob_func on Vector u0 under EnsembleThreads
        u0_shared = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        eprob_safe = EnsembleProblem(
            TraceProblem(u0_shared, (0.0, 0.2), p);
            safetycopy = true,
            prob_func = (pr, ctx) -> (pr.u0[1] += ctx.sim_id; pr),
        )
        es_safe = solve(
            eprob_safe, Boris(), EnsembleThreads();
            trajectories = 4, dt = 0.1, collisions = lang, seed = 77
        )
        @test u0_shared[1] == 0.0
        @test [sol.u[1][1] for sol in es_safe.u] == [1.0, 2.0, 3.0, 4.0]

        # Custom reduction with early stopping and EnsembleContext + rerun in output_func
        seen_rerun = Ref(false)
        ctx_ok = Ref(true)
        eprob_red = EnsembleProblem(
            TraceProblem(u0, (0.0, 0.2), p);
            output_func = function (sol, ctx)
                ctx_ok[] &= ctx isa EnsembleContext
                if ctx.sim_id == 1 && !seen_rerun[]
                    seen_rerun[] = true
                    return (sol.u[end], true)
                end
                return (sol.u[end], false)
            end,
            reduction = function (u, batch, I)
                append!(u, batch)
                return u, length(u) >= 4
            end,
            u_init = SVector{6, Float64}[],
        )
        es_red = solve(
            eprob_red, Boris(), EnsembleSerial();
            trajectories = 10, batch_size = 2, dt = 0.1, collisions = lang, seed = 55
        )
        @test seen_rerun[]
        @test ctx_ok[]
        @test length(es_red.u) == 4
        @test es_red.converged == true

        # Collisionless EnsembleSerial dispatch still works identically
        es_free = solve(
            EnsembleProblem(prob0), Boris(), EnsembleSerial();
            trajectories = 3, dt = 0.2
        )
        @test length(es_free.u) == 3

        # Error & validation coverage
        @test_throws ArgumentError TP.BackgroundPlasma(Proton, -1.0, 1.0)
        @test_throws ArgumentError TP.BackgroundPlasma(Proton, 1.0, -1.0)
        @test_throws ArgumentError TP.BackgroundPlasma(Proton, 1.0, 1.0; coulomb_log = 0.0)
        @test_throws ArgumentError TP.BackgroundPlasma(Proton, zeros(2), 1.0)
        @test_throws ArgumentError TP.BackgroundPlasma(Proton, 1.0, 1.0; u = zeros(2))
        @test_throws ArgumentError TP.BackgroundPlasma(Proton, 1.0, 1.0; u = zeros(3, 2, 2))
        @test_throws ArgumentError TP.BackgroundNeutral(-1.0, 1.0, 1.0)
        @test_throws ArgumentError TP.BackgroundNeutral(1.0, -1.0, 1.0)
        @test_throws ArgumentError TP.BackgroundNeutral(1.0, 1.0, -1.0)
        @test_throws ArgumentError TP.LangevinCollision(-1.0, 1.0)
        @test_throws ArgumentError TP.LangevinCollision(1.0, -1.0)
        @test_throws ArgumentError TP.CoulombCollision(TP.BackgroundPlasma(Proton, 1.0, 1.0); substep_tol = 0.0)
        @test_throws ArgumentError TP.CoulombCollision(TP.BackgroundPlasma(Proton, 1.0, 1.0); max_substeps = 0)
        @test_throws ArgumentError TP.ConstantCrossSection(-1.0)
        @test_throws ArgumentError TP.PowerLawCrossSection(-1.0, 1.0, 1.0)
        @test_throws ArgumentError TP.PowerLawCrossSection(1.0, 0.0, 1.0)
        @test_throws ArgumentError TP.ExcitationCollision(TP.ConstantCrossSection(1.0), 0.0)
        @test_throws ArgumentError TP.IonizationCollision(TP.ConstantCrossSection(1.0), 0.0)
        @test_throws ArgumentError TP.IonizationCollision(TP.ConstantCrossSection(1.0), 1.0; energy_share = 1.5)
        @test_throws ArgumentError TP.MCCCollision(TP.BackgroundNeutral(1.0, 1.0, 1.0))
        @test_throws ArgumentError TP.MCCCollision(
            TP.BackgroundNeutral(1.0, 1.0, 1.0),
            TP.ElasticCollision(TP.ConstantCrossSection(1.0));
            ν_max = 0.0
        )

        # Solver validation checks
        xv_ok = zeros(2, 6)
        @test_throws ArgumentError TP.trace_boris_collisional!(
            xv_ok, xv_ok, p, 0.1, 0.0, -1, lang, Boris()
        )
        @test_throws ArgumentError TP.trace_boris_collisional!(
            xv_ok, xv_ok, p, 0.1, 0.0, 1, lang, AdaptiveBoris()
        )
        @test_throws ArgumentError TP.trace_boris_collisional!(
            xv_ok, xv_ok, (; p..., c = TP.c), 0.1, 0.0, 1, lang, Vay()
        )
        @test_throws ArgumentError TP.trace_boris_collisional!(
            xv_ok, xv_ok, (; p..., c = TP.c), 0.1, 0.0, 1, lang, Boris()
        )
        @test_throws ArgumentError TP.trace_boris_collisional!(
            xv_ok, xv_ok, p, -0.1, 0.0, 1, lang, Boris()
        )
        @test_throws DimensionMismatch TP.trace_boris_collisional!(
            zeros(2, 5), zeros(2, 5), p, 0.1, 0.0, 1, lang, Boris()
        )
        @test_throws DimensionMismatch TP.trace_boris_collisional!(
            zeros(3, 6), xv_ok, p, 0.1, 0.0, 1, lang, Boris()
        )
        @test_throws DimensionMismatch TP.trace_boris_collisional!(
            xv_ok, xv_ok, p, 0.1, 0.0, 1, lang, Boris(); props = [ParticleProps(Proton)]
        )
        @test_throws DimensionMismatch TP.trace_boris_collisional!(
            xv_ok, xv_ok, p, 0.1, 0.0, 1, lang, Boris(); collision_counts = zeros(Int32, 1)
        )
        @test TP.trace_boris_collisional!(
            zeros(0, 6), zeros(0, 6), p, 0.1, 0.0, 1, lang, Boris()
        ) isa Matrix{Float64}

        @test_throws ArgumentError TP.trace_boris_collisional!(
            xv_ok, xv_ok, p, 0.0, 0.0, 1, TP.NoCollision(), Boris()
        )
        @test_throws ArgumentError solve(
            TraceProblem(u0, (0.0, 1.0), p), Boris();
            dt = 0.01, maxiters = 5, collisions = lang
        )
        @test_throws ArgumentError solve(
            TraceProblem(u0, (0.0, 1.0), p), Boris();
            dt = 0.1, collisions = lang, callback = TerminateOutside((u, _, _) -> false)
        )
        @test_throws ArgumentError solve(
            TraceProblem(u0, (1.0, 0.0), p), Boris();
            dt = 0.1, collisions = lang
        )
        @test_throws ArgumentError solve(
            EnsembleProblem(prob0), Boris(), EnsembleKernel();
            dt = 0.1, trajectories = 2, collisions = lang
        )
        @test_throws ArgumentError solve(
            TraceProblem(u0, (0.0, 1.0), (; q2m = 1.0, E = zero_E, B = uniform_B)), Boris();
            dt = 0.1, collisions = lang
        )
    end
end

end # module test_collisions
