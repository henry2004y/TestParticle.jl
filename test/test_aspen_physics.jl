module test_aspen_physics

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
using LinearAlgebra: norm, dot
using Statistics: mean
using ..test_common: zero_E

@testset "ASPEN Collision Physics" begin
    @testset "isbits invariants, docstrings, and trait checks" begin
        @test isbitstype(TP.AbsorbingShell{Float64})
        @test isbitstype(TP.IsotropicScattering)
        @test isbitstype(TP.ForwardScattering)
        @test isbitstype(TP.ScreenedRutherfordScattering{Float64})
        @test isbitstype(TP.FixedEnergyShare{Float64})
        @test isbitstype(TP.FixedSecondaryEnergy{Float64})
        @test isbitstype(TP.OpalSecondaryEnergy{Float64})

        bg1 = TP.BackgroundNeutral(44.0 * Proton.m, 1.0e14, 200.0)
        bg2 = TP.BackgroundNeutral(16.0 * Proton.m, 5.0e13, 200.0)
        cs = TP.ConstantCrossSection(1.0e-19)
        ch_cap = TP.ElectronCaptureCollision(cs, 0.0)
        ch_str = TP.ElectronStrippingCollision(cs, 13.6 * TP.eV)
        ch_el = TP.ElasticCollision(cs; scattering = TP.ScreenedRutherfordScattering(1.0e-2))
        ch_ex = TP.ExcitationCollision(cs, 2.0 * TP.eV; scattering = TP.ForwardScattering())
        ch_iz_opal = TP.IonizationCollision(
            cs, 15.0 * TP.eV;
            secondary = TP.OpalSecondaryEnergy(10.0 * TP.eV),
            scattering = TP.ForwardScattering(),
        )
        ch_iz_def = TP.IonizationCollision(cs, 15.0 * TP.eV; energy_share = 0.25)

        @test ch_iz_def.energy_share == 0.25
        @test ch_iz_opal.energy_share === nothing
        @test ch_iz_def.sigma === cs

        atm_Hp = TP.NeutralAtmosphere(
            TP.MCCCollision(bg1, ch_el, ch_ex, ch_cap),
            TP.MCCCollision(bg2, ch_iz_opal),
        )
        atm_H0 = TP.NeutralAtmosphere(
            TP.MCCCollision(bg1, ch_el, ch_str),
        )
        csc = TP.ChargeStateCollision(Int8(1) => atm_Hp, Int8(0) => atm_H0)

        @test isbitstype(typeof(atm_Hp))
        @test isbitstype(typeof(csc))
        @test !TP._has_charge_states(TP.NoCollision)
        @test !TP._has_charge_states(TP.LangevinCollision{Float64, Float64, TP.ZeroField, Float64})
        @test !TP._has_charge_states(typeof(TP.MCCCollision(bg1, ch_el)))
        @test TP._has_charge_states(typeof(TP.MCCCollision(bg1, ch_cap)))
        @test TP._has_charge_states(typeof(atm_Hp))
        @test TP._has_charge_states(typeof(csc))
        @test TP._has_charge_states(typeof(TP.CompositeCollision(TP.LangevinCollision(1.0, 1.0), atm_H0)))

        # Every new public symbol must carry its own docstring in Base.Docs.meta
        let docs_meta = Base.Docs.meta(TP)
            for sym in (
                    :AbsorbingShell,
                    :AbstractScatteringLaw,
                    :IsotropicScattering,
                    :ForwardScattering,
                    :ScreenedRutherfordScattering,
                    :TabulatedAngularScattering,
                    :AbstractSecondaryEnergyModel,
                    :FixedEnergyShare,
                    :FixedSecondaryEnergy,
                    :OpalSecondaryEnergy,
                    :TabulatedSecondaryEnergy,
                    :ElectronCaptureCollision,
                    :ElectronStrippingCollision,
                    :ChargeStateCollision,
                    :NeutralAtmosphere,
                )
                binding = Base.Docs.Binding(TP, sym)
                @test haskey(docs_meta, binding)
                doc_txt = join(first(values(docs_meta[binding].docs)).text, "\n")
                @test !isempty(strip(doc_txt))
            end
        end
    end

    @testset "AbsorbingShell geometry and boundaries" begin
        sh = TP.AbsorbingShell(1.0, 3.0; center = SA[1.0, 0.0, 0.0])
        sh2 = TP.AbsorbingShell((1.0, 0.0, 0.0), 1.0, 3.0)
        @test sh == sh2
        @test !TP.is_outside(SA[3.0, 0.0, 0.0], sh)
        @test TP.is_outside(SA[1.5, 0.0, 0.0], sh)
        @test TP.is_outside(SA[5.0, 0.0, 0.0], sh)
        @test sh(SA[1.5, 0.0, 0.0, 0.0, 0.0, 0.0], nothing, 0.0)
        @test !sh(SA[3.0, 0.0, 0.0, 0.0, 0.0, 0.0], nothing, 0.0)
        r_b, v_b, hit = TP.apply_boundary(SA[5.0, 0.0, 0.0], SA[1.0, 2.0, 3.0], sh)
        @test hit && r_b == SA[5.0, 0.0, 0.0] && v_b == SA[1.0, 2.0, 3.0]

        @test_throws ArgumentError TP.AbsorbingShell(-0.1, 2.0)
        @test_throws ArgumentError TP.AbsorbingShell(2.0, 2.0)
        @test_throws ArgumentError TP.AbsorbingShell(1.0, 2.0; center = (0.0, 0.0))

        # Integration with solve (inner exit and outer exit)
        p_free = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 0.0], q = 0.0, m = 1.0)
        sol_in = solve(
            TraceProblem(SA[1.5, 0.0, 0.0, -1.0, 0.0, 0.0], (0.0, 2.0), p_free), Boris();
            dt = 0.2, boundary = TP.AbsorbingShell(1.0, 3.0)
        )
        @test sol_in.retcode == ReturnCode.Terminated
        sol_out = solve(
            TraceProblem(SA[2.5, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 2.0), p_free), Boris();
            dt = 0.2, boundary = TP.AbsorbingShell(1.0, 3.0)
        )
        @test sol_out.retcode == ReturnCode.Terminated
    end

    @testset "Scattering laws & secondary-electron energy models" begin
        rng = TP._make_particle_rng(2026, 1)
        w = SA[3.0, 4.0, 0.0]
        g = norm(w)

        # ForwardScattering preserves direction with zero deflection and handles g == 0
        n_fwd, rng_f = TP._sample_cm_direction(TP.ForwardScattering(), w, g, 1.0, rng)
        @test rng_f == rng
        @test n_fwd ≈ w / g
        n_zero, _ = TP._sample_cm_direction(TP.ForwardScattering(), SA[0.0, 0.0, 0.0], 0.0, 1.0, rng)
        @test n_zero == SA[0.0, 0.0, 1.0]

        # ScreenedRutherfordScattering analytical expectation E[1 - cosθ] and elastic recoil ΔE
        η = 0.05
        law_ruth = TP.ScreenedRutherfordScattering(η)
        expected_one_m_cos = 2 * η * ((1 + η) * log((1 + η) / η) - 1)
        sum_one_m_cos = 0.0
        r_tmp = rng
        ĝ = w / g
        n_samples = 20_000
        max_norm_err = 0.0
        for _ in 1:n_samples
            n̂, r_tmp = TP._sample_cm_direction(law_ruth, w, g, 1.0, r_tmp)
            max_norm_err = max(max_norm_err, abs(norm(n̂) - 1.0))
            sum_one_m_cos += 1.0 - dot(n̂, ĝ)
        end
        @test max_norm_err <= 1.0e-12
        @test isapprox(sum_one_m_cos / n_samples, expected_one_m_cos; rtol = 0.04)

        # Callable η(E_cm) and g == 0 fallback
        law_ruth_fn = TP.ScreenedRutherfordScattering(E -> 0.02 + 0.01 * E)
        n_rf, _ = TP._sample_cm_direction(law_ruth_fn, w, g, 1.0, rng)
        @test norm(n_rf) ≈ 1.0 rtol = 1.0e-12
        @test TP._sample_cm_direction(law_ruth, SA[0.0, 0.0, 0.0], 0.0, 0.0, rng)[1] == SA[0.0, 0.0, 1.0]
        @test Adapt.adapt(CPU(), law_ruth).η == η

        # Exact two-body elastic recoil against cold stationary heavy target matches ΔE
        m = 1.0
        m_n = 4.0
        p = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 0.0], q = 0.0, m)
        bg_cold = TP.BackgroundNeutral(m_n, 100.0, 0.0; kB = 1.0)
        # Constant deflection cosine: degenerate 2×2 quantile table mapped identically to cosθ_fix = -0.5
        cos_fix = -0.5
        law_tab_fix = TP.TabulatedAngularScattering(
            [0.0, 10.0],
            fill(cos_fix, 2, 2),
        )
        v_in = SA[4.0, 0.0, 0.0]
        E_lab0 = 0.5 * m * sum(abs2, v_in)
        expected_ΔE = (2 * m * m_n / (m + m_n)^2) * E_lab0 * (1 - cos_fix)
        mcc_tab = TP.MCCCollision(
            bg_cold,
            TP.ElasticCollision(TP.ConstantCrossSection(1.0); scattering = law_tab_fix),
        )
        xv_el = repeat([0.0 0.0 0.0 v_in[1] 0.0 0.0], 100, 1)
        out_el = similar(xv_el)
        counts_el = zeros(Int32, 100)
        TP.trace_boris_collisional!(
            out_el, xv_el, p, 0.05, 0.0, 1, mcc_tab, Boris();
            seed = 12, collision_counts = counts_el
        )
        idx_el = findfirst(==(1), counts_el)
        @test idx_el !== nothing
        E_lab1 = 0.5 * m * sum(abs2, out_el[idx_el, 4:6])
        @test isapprox(E_lab0 - E_lab1, expected_ΔE; rtol = 1.0e-12)

        # TabulatedAngularScattering interpolation, binary search, and clamping
        law_tab_lin = TP.TabulatedAngularScattering(
            [1.0, 2.0, 3.0, 4.0],
            [0.0 0.2 0.4 0.6; 1.0 0.6 0.8 1.0],
        )
        @test TP._interp_cdf_table(law_tab_lin.energies, law_tab_lin.cos_theta_cdf, 0.0, 0.0) ≈ 0.0
        @test TP._interp_cdf_table(law_tab_lin.energies, law_tab_lin.cos_theta_cdf, 0.0, 0.5) ≈ 0.5
        @test TP._interp_cdf_table(law_tab_lin.energies, law_tab_lin.cos_theta_cdf, 1.5, 0.5) ≈ 0.45
        @test TP._interp_cdf_table(law_tab_lin.energies, law_tab_lin.cos_theta_cdf, 3.5, 0.5) ≈ 0.7
        @test TP._interp_cdf_table(law_tab_lin.energies, law_tab_lin.cos_theta_cdf, 5.0, 1.0) ≈ 1.0
        @test TP._sample_cm_direction(law_tab_lin, SA[0.0, 0.0, 0.0], 0.0, 1.0, rng)[1] == SA[0.0, 0.0, 1.0]

        # IsotropicScattering & IonizationCollision + OpalSecondaryEnergy trajectory smoke check
        mcc_ion = TP.MCCCollision(
            bg_cold,
            TP.IonizationCollision(
                TP.ConstantCrossSection(0.5), 1.0;
                secondary = TP.OpalSecondaryEnergy(5.0),
                scattering = TP.IsotropicScattering(),
            ),
            TP.ElasticCollision(
                TP.ConstantCrossSection(0.5);
                scattering = TP.IsotropicScattering(),
            ),
        )
        sol_ion = solve(
            TraceProblem(SA[0.0, 0.0, 0.0, 4.0, 0.0, 0.0], (0.0, 2.0), p), Boris();
            dt = 0.05, collisions = mcc_ion, seed = 99
        )
        @test 0.5 * m * sum(abs2, sol_ion.u[end][4:6]) < E_lab0

        # Secondary-electron models: FixedEnergyShare, FixedSecondaryEnergy, OpalSecondaryEnergy, TabulatedSecondaryEnergy
        m_share = TP.FixedEnergyShare(0.3)
        @test TP._sample_secondary_energy(m_share, 20.0, 10.0, rng)[1] ≈ 3.0
        m_fsec = TP.FixedSecondaryEnergy(4.0)
        @test TP._sample_secondary_energy(m_fsec, 20.0, 10.0, rng)[1] ≈ 4.0
        @test TP._sample_secondary_energy(m_fsec, 20.0, 2.0, rng)[1] ≈ 2.0
        m_fsec_fn = TP.FixedSecondaryEnergy(E -> 0.1 * E)
        @test TP._sample_secondary_energy(m_fsec_fn, 30.0, 10.0, rng)[1] ≈ 3.0
        @test Adapt.adapt(CPU(), m_fsec).E_sec == 4.0

        # OpalSecondaryEnergy analytical mean E[E_sec] = (w / (2 atan(E_max/w))) * log(1 + (E_max/w)^2)
        w_opal = 5.0
        max_frac = 0.5
        m_opal = TP.OpalSecondaryEnergy(w_opal; max_fraction = max_frac)
        @test TP._sample_secondary_energy(m_opal, 10.0, 0.0, rng)[1] == 0.0
        E_avail = 40.0
        E_max = max_frac * E_avail
        expected_opal_mean = (w_opal / (2 * atan(E_max / w_opal))) * log(1 + (E_max / w_opal)^2)
        s_opal = 0.0
        in_bounds = true
        r_op = rng
        for _ in 1:n_samples
            esec, r_op = TP._sample_secondary_energy(m_opal, 50.0, E_avail, r_op)
            in_bounds &= (0.0 <= esec <= E_max)
            s_opal += esec
        end
        @test in_bounds
        @test isapprox(s_opal / n_samples, expected_opal_mean; rtol = 0.03)

        m_tsec = TP.TabulatedSecondaryEnergy([10.0, 20.0], [1.0 2.0; 5.0 6.0])
        @test TP._sample_secondary_energy(m_tsec, 10.0, 0.0, rng)[1] == 0.0
        esec_t, _ = TP._sample_secondary_energy(m_tsec, 15.0, 10.0, rng)
        @test 1.5 <= esec_t <= 5.5

        # Validation errors for new scattering and secondary types
        @test_throws ArgumentError TP.ScreenedRutherfordScattering(0.0)
        @test_throws ArgumentError TP.TabulatedAngularScattering([1.0], [0.0; 0.5;;])
        @test_throws ArgumentError TP.TabulatedAngularScattering([2.0, 1.0], [0.0 0.0; 1.0 1.0])
        @test_throws ArgumentError TP.TabulatedAngularScattering([1.0, 2.0], [0.0 0.0])
        @test_throws DimensionMismatch TP.TabulatedAngularScattering([1.0, 2.0], [0.0; 0.5;;])
        @test_throws ArgumentError TP.TabulatedAngularScattering([1.0, 2.0], [-2.0 0.0; 0.0 0.0])
        @test_throws ArgumentError TP.FixedEnergyShare(-0.1)
        @test_throws ArgumentError TP.FixedEnergyShare(1.1)
        @test_throws ArgumentError TP.FixedSecondaryEnergy(-1.0)
        @test_throws ArgumentError TP.OpalSecondaryEnergy(0.0)
        @test_throws ArgumentError TP.OpalSecondaryEnergy(1.0; max_fraction = 0.0)
        @test_throws ArgumentError TP.TabulatedSecondaryEnergy([1.0, 2.0], [-1.0 0.0; 1.0 2.0])
    end

    @testset "Charge-state switching (H+ <-> H0), Lorentz toggle, & NeutralAtmosphere" begin
        # 1. Equilibrium charge fraction f_{H+} = σ_01 / (σ_10 + σ_01) with ν_max = nothing and ν_max > 0
        m = 1.0
        q = 1.0
        B0 = 1.0
        E_force(r, t) = SA[0.0, 0.0, 0.0]
        B_z(r, t) = SA[0.0, 0.0, B0]
        p = prepare(; E = E_force, B = B_z, q, m)

        bg = TP.BackgroundNeutral(1.0e8, 2.0, 0.0; kB = 1.0)
        σ10 = 0.3
        σ01 = 0.7
        eq_frac = σ01 / (σ10 + σ01)

        ch_cap_0 = TP.ElectronCaptureCollision(TP.ConstantCrossSection(σ10), 0.0)
        ch_str_1 = TP.ElectronStrippingCollision(
            TP.ConstantCrossSection(σ01), 0.01;
            secondary = TP.FixedSecondaryEnergy(0.0),
        )
        csc_direct = TP.ChargeStateCollision(
            Int8(1) => TP.MCCCollision(bg, ch_cap_0),
            Int8(0) => TP.MCCCollision(bg, ch_str_1),
        )
        csc_null = TP.ChargeStateCollision(
            Int8(1) => TP.MCCCollision(bg, ch_cap_0; ν_max = 100.0),
            Int8(0) => TP.MCCCollision(bg, ch_str_1; ν_max = 100.0),
        )

        N_cs = 2000
        xv_cs = zeros(Float64, N_cs, 6)
        xv_cs[:, 4] .= 5.0 # v = 5 => ν = 2 * σ * 5 = 3 and 7 s⁻¹
        for csc_mode in (csc_direct, csc_null)
            st_in = fill(Int8(1), N_cs)
            st_out = zeros(Int8, N_cs)
            out_cs = similar(xv_cs)
            TP.trace_boris_collisional!(
                out_cs, xv_cs, p, 0.05, 0.0, 40, csc_mode, Boris();
                seed = 77, states_in = st_in, states_out = st_out
            )
            @test isapprox(count(==(1), st_out) / N_cs, eq_frac; atol = 0.04)
        end

        # 2. Lorentz force ON for H+ (state == 1) vs straight-line for H0 (state == 0), with stripping back to H+
        # Pure neutral trajectory moves straight in x under zero E, non-zero B
        u0_n = SA[0.0, 0.0, 0.0, 10.0, 0.0, 0.0]
        passive_csc = TP.ChargeStateCollision(
            Int8(1) => TP.MCCCollision(bg, ch_cap_0),
        )
        sol_neutral = solve(
            TraceProblem(u0_n, (0.0, 1.0), p), Boris();
            dt = 0.05, collisions = passive_csc, initial_state = 0
        )
        @test sol_neutral.u[end][1] ≈ 10.0 rtol = 1.0e-12
        @test abs(sol_neutral.u[end][2]) < 1.0e-12
        @test sol_neutral.u[end][4] ≈ 10.0 rtol = 1.0e-12

        # Stripping from H0 (initial_state = 0) turns Lorentz force ON as H+ (state = 1)
        bg_fast = TP.BackgroundNeutral(1.0e8, 100.0, 0.0; kB = 1.0)
        csc_strip = TP.ChargeStateCollision(
            Int8(0) => TP.MCCCollision(
                bg_fast,
                TP.ElectronStrippingCollision(TP.ConstantCrossSection(1.0), 0.1),
            ),
        )
        st_in_s = Int8[0]
        st_out_s = Int8[0]
        xv_s_in = Float64[0.0 0.0 0.0 10.0 0.0 0.0]
        xv_s_out = similar(xv_s_in)
        TP.trace_boris_collisional!(
            xv_s_out, xv_s_in, p, 0.05, 0.0, 20, csc_strip, Boris();
            seed = 1, states_in = st_in_s, states_out = st_out_s
        )
        @test st_out_s[1] == 1
        @test abs(xv_s_out[1, 5]) > 1.0 # gyration deflected vy after stripping to H+

        # Gravity external force F still accelerates H0 (q_state == 0)
        p_grav = prepare(; E = E_force, B = B_z, F = (r, t) -> SA[0.0, 0.0, -2.0], q = 1.0, m = 1.0)
        sol_grav = solve(
            TraceProblem(SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p_grav), Boris();
            dt = 0.05, collisions = passive_csc, initial_state = 0
        )
        @test sol_grav.u[end][1] ≈ 1.0 rtol = 1.0e-12
        @test sol_grav.u[end][6] ≈ -2.0 rtol = 1.0e-12

        # Threshold gating of ElectronCaptureCollision(ΔE > 0) and ElectronStrippingCollision(E_strip)
        cap_thresh = TP.ElectronCaptureCollision(TP.ConstantCrossSection(1.0), 5.0)
        str_thresh = TP.ElectronStrippingCollision(TP.ConstantCrossSection(1.0), 5.0)
        @test TP._channel_sigma(cap_thresh, 4.0) == 0.0 && TP._channel_sigma(cap_thresh, 6.0) == 1.0
        @test TP._channel_sigma(str_thresh, 4.0) == 0.0 && TP._channel_sigma(str_thresh, 6.0) == 1.0

        # 3. Multi-species NeutralAtmosphere branching ratios (ν_max = nothing and ν_max > 0)
        # Distinguish species by distinct ExcitationCollision ΔE₁ vs ΔE₂ at high target mass m_n = 1e8
        p_vac = prepare(; E = E_force, B = (r, t) -> SA[0.0, 0.0, 0.0], q = 0.0, m = 1.0)
        bg_vac = TP.BackgroundNeutral(1.0e8, 0.0, 0.0; kB = 1.0)
        bg_s1 = TP.BackgroundNeutral(1.0e8, 1.0, 0.0; kB = 1.0)
        bg_s2 = TP.BackgroundNeutral(1.0e8, 3.0, 0.0; kB = 1.0)
        atm_multi = TP.NeutralAtmosphere(
            TP.MCCCollision(bg_vac, TP.ExcitationCollision(TP.ConstantCrossSection(1.0), 1.0)),
            TP.MCCCollision(
                bg_s1, TP.ExcitationCollision(TP.ConstantCrossSection(0.1), 2.0; scattering = TP.ForwardScattering())
            ),
            TP.MCCCollision(
                bg_s2, TP.ExcitationCollision(TP.ConstantCrossSection(0.1), 6.0; scattering = TP.ForwardScattering())
            );
            ν_max = 10.0,
        )
        # Wait time fast-skip (T=0.05 => expected ν_tot * dt = 0.4 * 10 * 0.05) vs direct branching
        N_atmo = 2000
        xv_a0 = zeros(Float64, N_atmo, 6)
        xv_a0[:, 4] .= 4.0 # E_0 = 8.0 J; ν_1 = 0.4, ν_2 = 1.2 => total = 1.6 s⁻¹ => branch 1 = 0.25, branch 2 = 0.75
        out_a_null = similar(xv_a0)
        c_a_null = zeros(Int32, N_atmo)
        TP.trace_boris_collisional!(
            out_a_null, xv_a0, p_vac, 0.05, 0.0, 1, atm_multi, Boris();
            seed = 313, collision_counts = c_a_null
        )
        n1 = count(i -> c_a_null[i] == 1 && isapprox(0.5 * sum(abs2, out_a_null[i, 4:6]), 6.0; atol = 1.0e-5), 1:N_atmo)
        n2 = count(i -> c_a_null[i] == 1 && isapprox(0.5 * sum(abs2, out_a_null[i, 4:6]), 2.0; atol = 1.0e-5), 1:N_atmo)
        @test n1 > 0 && n2 > 0
        @test isapprox(n2 / (n1 + n2), 0.75; atol = 0.06)

        # Zero-density & direct ν_max = nothing path in NeutralAtmosphere + bound violation error
        atm_direct = TP.NeutralAtmosphere(atm_multi.species[1], atm_multi.species[2], atm_multi.species[3])
        out_a_dir = similar(xv_a0[1:400, :])
        c_a_dir = zeros(Int32, 400)
        TP.trace_boris_collisional!(
            out_a_dir, xv_a0[1:400, :], p_vac, 0.2, 0.0, 1, atm_direct, Boris();
            seed = 314, collision_counts = c_a_dir
        )
        @test sum(c_a_dir) > 0

        atm_vac = TP.NeutralAtmosphere(atm_multi.species[1])
        out_av = similar(xv_a0[1:4, :])
        TP.trace_boris_collisional!(out_av, xv_a0[1:4, :], p_vac, 0.1, 0.0, 1, atm_vac, Boris())
        @test out_av[:, 4] == xv_a0[1:4, 4]

        atm_bad_bound = TP.NeutralAtmosphere(atm_multi.species...; ν_max = 0.05)
        @test_throws ErrorException solve(
            TraceProblem(SVector{6}(xv_a0[1, :]), (0.0, 200.0), p_vac), Boris();
            dt = 200.0, collisions = atm_bad_bound, seed = 109
        )

        # Validation errors on new types
        cs_err = TP.ConstantCrossSection(1.0)
        @test_throws ArgumentError TP.ElectronCaptureCollision(cs_err, -0.1)
        @test_throws ArgumentError TP.ElectronStrippingCollision(cs_err, 0.0)
        @test_throws ArgumentError TP.NeutralAtmosphere()
        @test_throws ArgumentError TP.NeutralAtmosphere(atm_multi.species[1]; ν_max = 0.0)
        @test_throws ArgumentError TP.ChargeStateCollision()
        @test_throws ArgumentError TP.ChargeStateCollision(1 => TP.NoCollision(), 1 => TP.NoCollision())
    end

    @testset "CPU & JLBackend bit-exactness with ASPEN features & Float32" begin
        JLArrays.allowscalar(false)
        try
            # Spatial FieldInterpolator density + TabulatedAngularScattering + TabulatedSecondaryEnergy +
            # NeutralAtmosphere + ChargeStateCollision + AbsorbingShell + states_in/states_out
            x = -5.0:2.5:5.0
            y = -5.0:2.5:5.0
            z = -5.0:2.5:5.0
            B_grid = [SA[0.0, 0.0, 1.0 + 0.05 * xi] for xi in x, _ in y, _ in z]
            n_grid = [1.0 + 0.1 * abs(xi) for xi in x, _ in y, _ in z]
            B_fi = build_interpolator(B_grid, x, y, z, 1, TP.ClampExtrap())
            n_fi = build_interpolator(n_grid, x, y, z, 1, TP.ClampExtrap())

            p = prepare(; E = zero_E, B = B_fi, q = 1.0, m = 1.0)
            bg_co2 = TP.BackgroundNeutral(4.0, n_fi, 0.2; kB = 1.0)
            bg_o = TP.BackgroundNeutral(2.0, 0.5, 0.2; kB = 1.0)
            law_tab = TP.TabulatedAngularScattering([0.0, 5.0], [-0.5 0.0; 1.0 1.0])
            sec_tab = TP.TabulatedSecondaryEnergy([0.0, 5.0], [0.05 0.1; 0.2 0.4])
            cs_const = TP.ConstantCrossSection(0.15)

            atm_Hp = TP.NeutralAtmosphere(
                TP.MCCCollision(
                    bg_co2,
                    TP.ElasticCollision(cs_const; scattering = TP.ScreenedRutherfordScattering(0.1)),
                    TP.ElectronCaptureCollision(cs_const, 0.1; scattering = TP.ForwardScattering()),
                ),
                TP.MCCCollision(
                    bg_o,
                    TP.IonizationCollision(cs_const, 0.2; secondary = TP.OpalSecondaryEnergy(0.2)),
                );
                ν_max = 10.0,
            )
            atm_H0 = TP.NeutralAtmosphere(
                TP.MCCCollision(
                    bg_co2,
                    TP.ElasticCollision(cs_const; scattering = law_tab),
                    TP.ElectronStrippingCollision(cs_const, 0.2; secondary = sec_tab),
                );
                ν_max = 10.0,
            )
            csc = TP.ChargeStateCollision(Int8(1) => atm_Hp, Int8(0) => atm_H0)
            shell = TP.AbsorbingShell(0.5, 4.5)

            # Extension adaptation helpers coverage on CPU
            ext = Base.get_extension(TP, :TestParticleBorisPushersExt)
            @test ext !== nothing
            @test ext._adapt_collision(csc, CPU()) === csc
            @test ext._adapt_collision(atm_Hp, CPU()) === atm_Hp
            @test TP.Adapt.adapt(CPU(), csc) isa TP.ChargeStateCollision

            xv0 = Float64[
                1.5 0.0 0.0 1.5 0.3 -0.2
                2.0 0.2 -0.1 1.8 -0.5 0.4
                -2.0 0.0 0.0 -1.2 0.8 0.1
                0.0 2.5 0.0 0.4 -2.0 0.3
            ]
            st_in = Int8[1, 0, 1, 0]
            out_cpu = similar(xv0)
            c_cpu = zeros(Int32, 4)
            st_out_cpu = zeros(Int8, 4)
            TP.trace_boris_collisional!(
                out_cpu, xv0, p, 0.05, 0.0, 12, csc, Boris();
                boundary = shell, seed = 555, collision_counts = c_cpu,
                states_in = st_in, states_out = st_out_cpu, backend = CPU()
            )

            out_jl = JLArray(zeros(size(xv0)))
            c_jl = JLArray(zeros(Int32, 4))
            st_out_jl = JLArray(zeros(Int8, 4))
            # Pass host `states_in` directly to exercise host->device adaptation path too
            TP.trace_boris_collisional!(
                out_jl, JLArray(xv0), p, 0.05, 0.0, 12, csc, Boris();
                boundary = shell, seed = 555, collision_counts = c_jl,
                states_in = st_in, states_out = st_out_jl, backend = JLBackend()
            )
            @test Array(out_jl) ≈ out_cpu rtol = 1.0e-12
            @test Array(c_jl) == c_cpu
            @test Array(st_out_jl) == st_out_cpu

            # Validation mismatches on states_in / states_out
            @test_throws DimensionMismatch TP.trace_boris_collisional!(
                out_cpu, xv0, p, 0.05, 0.0, 1, csc, Boris(); states_in = Int8[1, 0]
            )
            @test_throws DimensionMismatch TP.trace_boris_collisional!(
                out_cpu, xv0, p, 0.05, 0.0, 1, csc, Boris(); states_out = Int8[1, 0]
            )

            # SI Float32 Proton H+/H0 GPU + CPU execution
            p32 = prepare(; E = zero_E, B = (r, t) -> SA[0.0f0, 0.0f0, 1.0f-7], species = Proton)
            bg32 = TP.BackgroundNeutral(44.0f0 * Float32(Proton.m), 1.0f18, 200.0f0)
            cs32 = TP.ConstantCrossSection(1.0f-19)
            csc32 = TP.ChargeStateCollision(
                Int8(1) => TP.MCCCollision(bg32, TP.ElectronCaptureCollision(cs32, Float32(13.6 * TP.eV))),
                Int8(0) => TP.MCCCollision(
                    bg32,
                    TP.ElectronStrippingCollision(
                        cs32, Float32(13.6 * TP.eV);
                        secondary = TP.OpalSecondaryEnergy(Float32(10.0 * TP.eV)),
                    ),
                ),
            )
            xv32 = Float32[
                0.0 0.0 0.0 5.0f5 0.0 0.0
                0.0 0.0 0.0 5.0f5 1.0f5 0.0
            ]
            out32_cpu = similar(xv32)
            st32_cpu = zeros(Int8, 2)
            TP.trace_boris_collisional!(
                out32_cpu, xv32, p32, 1.0f-3, 0.0f0, 10, csc32, Boris();
                seed = 7, states_out = st32_cpu, backend = CPU()
            )
            out32_jl = JLArray(zeros(Float32, size(xv32)))
            st32_jl = JLArray(zeros(Int8, 2))
            TP.trace_boris_collisional!(
                out32_jl, JLArray(xv32), p32, 1.0f-3, 0.0f0, 10, csc32, Boris();
                seed = 7, states_out = st32_jl
            )
            @test all(isfinite, Array(out32_jl))
            @test Array(out32_jl) ≈ out32_cpu rtol = 1.0e-5
            @test Array(st32_jl) == st32_cpu
        finally
            JLArrays.allowscalar(true)
        end
    end

    @testset "Fixed-charge initial states, Coulomb scaling, & null-collision re-dispatch" begin
        let
            # 1. `solve` honors `initial_state != 1` with NoCollision() and fixed-charge MCCCollision
            p = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 1.0], q = 1.0, m = 1.0)
            p_2q = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 1.0], q = 2.0, m = 1.0)
            u0 = SA[0.0, 0.0, 0.0, 2.0, 0.0, 0.0]
            prob = TraceProblem(u0, (0.0, 1.0), p)
            prob_2q = TraceProblem(u0, (0.0, 1.0), p_2q)

            sol_nocoll_0 = solve(prob, Boris(); dt = 0.05, initial_state = 0)
            @test sol_nocoll_0.u[end] ≈ SA[2.0, 0.0, 0.0, 2.0, 0.0, 0.0] atol = 1.0e-12
            sol_nocoll_2 = solve(prob, Boris(); dt = 0.05, initial_state = 2)
            sol_2q_1 = solve(prob_2q, Boris(); dt = 0.05, initial_state = 1)
            @test sol_nocoll_2.u[end] ≈ sol_2q_1.u[end] rtol = 1.0e-12

            # Fixed-charge elastic MCC with `initial_state = 0` stays straight; `initial_state = 2` matches `2q`
            bg_zero = TP.BackgroundNeutral(1.0, 0.0, 0.0; kB = 1.0)
            mcc_el = TP.MCCCollision(bg_zero, TP.ElasticCollision(TP.ConstantCrossSection(1.0)))
            sol_mcc_0 = solve(prob, Boris(); dt = 0.05, collisions = mcc_el, initial_state = 0, seed = 11)
            @test sol_mcc_0.u[end] ≈ SA[2.0, 0.0, 0.0, 2.0, 0.0, 0.0] atol = 1.0e-12
            sol_mcc_2 = solve(prob, Boris(); dt = 0.05, collisions = mcc_el, initial_state = 2, seed = 11)
            sol_mcc_2q = solve(prob_2q, Boris(); dt = 0.05, collisions = mcc_el, initial_state = 1, seed = 11)
            sol_mcc_1 = solve(prob, Boris(); dt = 0.05, collisions = mcc_el, initial_state = 1, seed = 11)
            @test sol_mcc_2.u[end] ≈ sol_mcc_2q.u[end] rtol = 1.0e-12
            @test sol_mcc_2.u[end] ≈ sol_2q_1.u[end] rtol = 5.0e-3

            # Remainder timestep check when `initial_state != 1` (covers both collisionless & collisional remainder)
            prob_rem = TraceProblem(u0, (0.0, 0.23), p)
            sol_rem_0 = solve(prob_rem, Boris(); dt = 0.1, initial_state = 0)
            sol_rem_mcc_0 = solve(prob_rem, Boris(); dt = 0.1, collisions = mcc_el, initial_state = 0)
            @test sol_rem_0.u[end] ≈ SA[0.46, 0.0, 0.0, 2.0, 0.0, 0.0] atol = 1.0e-12
            @test sol_rem_mcc_0.u[end] ≈ SA[0.46, 0.0, 0.0, 2.0, 0.0, 0.0] atol = 1.0e-12

            # 2. `trace_boris_collisional!` honors `states_in` on NoCollision and fixed-charge MCCCollision (CPU & JLBackend)
            JLArrays.allowscalar(false)
            try
                xv_st = Float64[
                    0.0 0.0 0.0 2.0 0.0 0.0
                    0.0 0.0 0.0 2.0 0.0 0.0
                    0.0 0.0 0.0 2.0 0.0 0.0
                ]
                st_in = Int8[0, 1, 2]
                out_nc_cpu = similar(xv_st)
                st_nc_cpu = zeros(Int8, 3)
                TP.trace_boris_collisional!(
                    out_nc_cpu, xv_st, p, 0.05, 0.0, 20, TP.NoCollision(), Boris();
                    states_in = st_in, states_out = st_nc_cpu, backend = CPU()
                )
                @test out_nc_cpu[1, :] ≈ [2.0, 0.0, 0.0, 2.0, 0.0, 0.0] atol = 1.0e-12
                @test out_nc_cpu[2, :] ≈ Vector(sol_mcc_1.u[end]) rtol = 1.0e-12
                @test out_nc_cpu[3, :] ≈ Vector(sol_mcc_2q.u[end]) rtol = 1.0e-12
                @test st_nc_cpu == st_in

                out_nc_jl = JLArray(zeros(size(xv_st)))
                st_nc_jl = JLArray(zeros(Int8, 3))
                TP.trace_boris_collisional!(
                    out_nc_jl, JLArray(xv_st), p, 0.05, 0.0, 20, TP.NoCollision(), Boris();
                    states_in = st_in, states_out = st_nc_jl, backend = JLBackend()
                )
                @test Array(out_nc_jl) ≈ out_nc_cpu rtol = 1.0e-12
                @test Array(st_nc_jl) == st_nc_cpu

                out_mcc_cpu = similar(xv_st)
                TP.trace_boris_collisional!(
                    out_mcc_cpu, xv_st, p, 0.05, 0.0, 20, mcc_el, Boris();
                    states_in = st_in, seed = 21, backend = CPU()
                )
                @test out_mcc_cpu ≈ out_nc_cpu rtol = 1.0e-12
            finally
                JLArrays.allowscalar(true)
            end

            # 3. `CoulombCollision` scales q2m by charge state (state 0 => 0 drag, state 2 => q2m = 2*p.q2m)
            bg_coul = TP.BackgroundPlasma(; q = 1.0, m = 1.0, n = 0.5, T = 0.1, coulomb_log = 10.0, kB = 1.0, eps0 = 1.0)
            coul = TP.CoulombCollision(bg_coul)
            p_noB = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 0.0], q = 1.0, m = 1.0)
            p_noB_2q = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 0.0], q = 2.0, m = 1.0)

            sol_coul_0 = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 5.0, 0.0, 0.0], (0.0, 1.0), p_noB), Boris();
                dt = 0.05, collisions = coul, initial_state = 0, seed = 44
            )
            @test sol_coul_0.u[end][4:6] == SA[5.0, 0.0, 0.0]

            sol_coul_s2 = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 5.0, 0.0, 0.0], (0.0, 0.2), p_noB), Boris();
                dt = 0.05, collisions = coul, initial_state = 2, seed = 44
            )
            sol_coul_2q = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 5.0, 0.0, 0.0], (0.0, 0.2), p_noB_2q), Boris();
                dt = 0.05, collisions = coul, initial_state = 1, seed = 44
            )
            @test sol_coul_s2.u[end] ≈ sol_coul_2q.u[end] rtol = 1.0e-12

            # Verify CompositeCollision inside ChargeStateCollision applies zero Coulomb drag after capture
            bg_cap = TP.BackgroundNeutral(1000.0, 50.0, 0.0; kB = 1.0)
            mcc_cap_only = TP.MCCCollision(bg_cap, TP.ElectronCaptureCollision(TP.ConstantCrossSection(1.0), 0.0))
            comp_cap_coul = TP.CompositeCollision(mcc_cap_only, coul)
            xv_cc = repeat([0.0 0.0 0.0 10.0 0.0 0.0], 20, 1)
            out_cc = similar(xv_cc)
            st_cc = zeros(Int8, 20)
            TP.trace_boris_collisional!(
                out_cc, xv_cc, p_noB, 0.05, 0.0, 1,
                TP.ChargeStateCollision(1 => comp_cap_coul, 0 => TP.NoCollision()),
                Boris();
                seed = 77, states_out = st_cc
            )
            out_cap_only = similar(xv_cc)
            TP.trace_boris_collisional!(
                out_cap_only, xv_cc, p_noB, 0.05, 0.0, 1,
                TP.ChargeStateCollision(1 => mcc_cap_only, 0 => TP.NoCollision()),
                Boris();
                seed = 77
            )
            @test all(==(Int8(0)), st_cc)
            @test out_cc ≈ out_cap_only rtol = 1.0e-12
            @test all(i -> isapprox(out_cc[i, 4:6], [10.0, 0.0, 0.0]; atol = 1.0e-12), 1:20)

            # 4. `ChargeStateCollision` null-collision intra-step re-dispatch
            # 4a. Single capture event with ΔE = 1.0 and ν_max >> 1/dt stops immediately upon capture
            ΔE_cap = 1.0
            bg_fast = TP.BackgroundNeutral(1.0e6, 5.0, 0.0; kB = 1.0)
            v0_cap = 5.0
            E0_cap = 0.5 * 1.0 * v0_cap^2
            mcc_cap_null = TP.MCCCollision(
                bg_fast,
                TP.ElectronCaptureCollision(TP.ConstantCrossSection(1.0), ΔE_cap);
                ν_max = 100.0
            )
            csc_cap_only = TP.ChargeStateCollision(1 => mcc_cap_null, 0 => TP.NoCollision())
            xv_cnull = repeat([0.0 0.0 0.0 v0_cap 0.0 0.0], 64, 1)
            out_cnull = similar(xv_cnull)
            cnt_cnull = zeros(Int32, 64)
            st_cnull = zeros(Int8, 64)
            TP.trace_boris_collisional!(
                out_cnull, xv_cnull, p_noB, 0.5, 0.0, 1, csc_cap_only, Boris();
                seed = 314, collision_counts = cnt_cnull, states_out = st_cnull
            )
            @test all(c -> c <= Int32(1), cnt_cnull)
            @test all(==(Int8(0)), st_cnull)
            @test all(
                i -> isapprox(E0_cap - 0.5 * sum(abs2, out_cnull[i, 4:6]), ΔE_cap; rtol = 1.0e-5),
                1:64,
            )

            # 4b. Single-step (nt = 1) large-dt equilibrium for H+ <-> H0 with ν_max in both MCCCollision & NeutralAtmosphere
            v_eq = 10.0
            n_eq = 100.0
            bg_eq = TP.BackgroundNeutral(1.0e6, n_eq, 0.0; kB = 1.0)
            σ10 = 0.04
            σ01 = 0.01
            mcc_1 = TP.MCCCollision(bg_eq, TP.ElectronCaptureCollision(TP.ConstantCrossSection(σ10), 0.0); ν_max = 60.0)
            mcc_0 = TP.MCCCollision(bg_eq, TP.ElectronStrippingCollision(TP.ConstantCrossSection(σ01), 1.0e-4); ν_max = 30.0)
            csc_null_eq = TP.ChargeStateCollision(1 => mcc_1, 0 => mcc_0)

            n_eq_p = 4000
            xv_eq = repeat([0.0 0.0 0.0 v_eq 0.0 0.0], n_eq_p, 1)
            out_eq = similar(xv_eq)
            st_eq = zeros(Int8, n_eq_p)
            # Single step dt = 1.0 (~40 captures and ~10 strippings per particle if re-dispatched properly)
            TP.trace_boris_collisional!(
                out_eq, xv_eq, p_noB, 1.0, 0.0, 1, csc_null_eq, Boris();
                seed = 808, states_out = st_eq
            )
            f_Hp_null = count(==(Int8(1)), st_eq) / n_eq_p
            @test abs(f_Hp_null - σ01 / (σ10 + σ01)) < 0.03

            # Same check via NeutralAtmosphere null-collision mode + CompositeCollision inside ChargeStateCollision
            natm_1 = TP.NeutralAtmosphere(mcc_1; ν_max = 60.0)
            natm_0 = TP.NeutralAtmosphere(mcc_0; ν_max = 30.0)
            lang_zero = TP.LangevinCollision(0.0, 0.0; kB = 1.0)
            csc_natm_eq = TP.ChargeStateCollision(
                1 => TP.CompositeCollision(natm_1, lang_zero),
                0 => natm_0,
            )
            st_natm_eq = zeros(Int8, n_eq_p)
            TP.trace_boris_collisional!(
                out_eq, xv_eq, p_noB, 1.0, 0.0, 1, csc_natm_eq, Boris();
                seed = 808, states_out = st_natm_eq
            )
            @test st_natm_eq == st_eq
        end
    end

    @testset "Collisionless solve zero-regression inference check" begin
        p = prepare(; E = zero_E, B = (r, t) -> SA[0.0, 0.0, 1.0], q = 1.0, m = 1.0)
        prob = TraceProblem(SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 1.0), p)
        sol = @inferred solve(prob, Boris(); dt = 0.05)
        @test sol.retcode == ReturnCode.Success
    end
end

end # module test_aspen_physics
