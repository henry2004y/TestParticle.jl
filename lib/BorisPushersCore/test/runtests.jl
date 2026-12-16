using Test
using BorisPushersCore

@testset "Zero-dependency isolation" begin
    let loaded = Set(k.name for k in keys(Base.loaded_modules))
        for pkg in (
                "StaticArraysCore", "StaticArrays", "Adapt", "KernelAbstractions",
                "Atomix", "UnsafeAtomics", "SciMLBase", "OrdinaryDiffEqCore",
                "MuladdMacro",
            )
            @test !(pkg in loaded)
        end
    end
end

@testset "API surface and ambiguities" begin
    @test all(
        name -> isdefined(BorisPushersCore, name), names(BorisPushersCore; all = false)
    )
    @test isempty(Test.detect_ambiguities(BorisPushersCore))
end

@testset "Pure Base NTuple and Vector kernels" begin
    let v = (0.4, -0.3, 0.2),
            E = (0.05, -0.02, 0.01),
            B = (0.1, 0.2, 1.0),
            qdt2m = 0.05,
            inv_c2 = 1.0

        @test isbitstype(typeof(BorisPusher()))
        @test isbitstype(typeof(VayPusher()))
        @test isbitstype(typeof(HigueraCaryPusher()))
        @test isbitstype(typeof(MultistepBorisPusher{4}(; n = 2)))
        @test_throws ArgumentError MultistepBorisPusher{1}(; n = 1)
        @test_throws ArgumentError MultistepBorisPusher{2}(; n = 0)

        for res in (
                update_velocity_boris(v, E, B, qdt2m),
                update_velocity_boris(v, E, B, qdt2m, inv_c2),
                update_velocity_vay(v, E, B, qdt2m, inv_c2),
                update_velocity_higuera_cary(v, E, B, qdt2m, inv_c2),
                update_velocity_multistep(v, E, B, qdt2m, 2, Val(2)),
                update_velocity_multistep(v, E, B, qdt2m, 2, Val(4)),
                update_velocity_multistep(v, E, B, qdt2m, 2, Val(6)),
                update_velocity_multistep(v, E, B, qdt2m, inv_c2, 2, Val(4)),
                BorisPushersCore.boris_rotate(v, (0.01, 0.02, 0.05)),
            )
            @test res isa NTuple{3, Float64}
        end

        @test BorisPushersCore.lorentz_factor(v, inv_c2) ≈
            sqrt(1.0 + (0.4^2 + 0.3^2 + 0.2^2) * inv_c2)

        # Tag dispatch matches direct functions
        @test push_velocity(BorisPusher(), v, E, B, qdt2m) ===
            update_velocity_boris(v, E, B, qdt2m)
        @test push_velocity(BorisPusher(), v, E, B, qdt2m, inv_c2) ===
            update_velocity_boris(v, E, B, qdt2m, inv_c2)
        @test push_velocity(VayPusher(), v, E, B, qdt2m, inv_c2) ===
            update_velocity_vay(v, E, B, qdt2m, inv_c2)
        @test push_velocity(HigueraCaryPusher(), v, E, B, qdt2m, inv_c2) ===
            update_velocity_higuera_cary(v, E, B, qdt2m, inv_c2)
        @test push_velocity(MultistepBorisPusher{4}(; n = 3), v, E, B, qdt2m) ===
            update_velocity_multistep(v, E, B, qdt2m, 3, Val(4))
        @test push_velocity(MultistepBorisPusher{6}(; n = 2), v, E, B, qdt2m, inv_c2) ===
            update_velocity_multistep(v, E, B, qdt2m, inv_c2, 2, Val(6))

        # Float32 preservation and zero allocation
        v32 = (0.4f0, -0.3f0, 0.2f0)
        E32 = (0.05f0, -0.02f0, 0.01f0)
        B32 = (0.1f0, 0.2f0, 1.0f0)
        q32 = 0.05f0
        ic32 = 1.0f0
        for f in (
                () -> update_velocity_boris(v32, E32, B32, q32),
                () -> update_velocity_boris(v32, E32, B32, q32, ic32),
                () -> update_velocity_vay(v32, E32, B32, q32, ic32),
                () -> update_velocity_higuera_cary(v32, E32, B32, q32, ic32),
                () -> update_velocity_multistep(v32, E32, B32, q32, 2, Val(4)),
                () -> update_velocity_multistep(v32, E32, B32, q32, ic32, 2, Val(4)),
            )
            r32 = f()
            @test r32 isa NTuple{3, Float32}
            @test @allocated(f()) == 0
        end

        # Kick variants agree with E when kick = qdt2m * E
        kick = (qdt2m * E[1], qdt2m * E[2], qdt2m * E[3])
        @test BorisPushersCore.update_velocity_boris_kick(v, kick, B, qdt2m) ==
            update_velocity_boris(v, E, B, qdt2m)
        @test BorisPushersCore.update_velocity_boris_kick(v, kick, B, qdt2m, inv_c2) ==
            update_velocity_boris(v, E, B, qdt2m, inv_c2)
        @test BorisPushersCore.update_velocity_vay_kick(v, kick, B, qdt2m, inv_c2) ==
            update_velocity_vay(v, E, B, qdt2m, inv_c2)
        @test BorisPushersCore.update_velocity_higuera_cary_kick(
            v, kick, B, qdt2m, inv_c2
        ) == update_velocity_higuera_cary(v, E, B, qdt2m, inv_c2)
        @test BorisPushersCore.update_velocity_multistep_kick(
            v, kick, B, qdt2m, 2, Val(4)
        ) == update_velocity_multistep(v, E, B, qdt2m, 2, Val(4))
        @test BorisPushersCore.update_velocity_multistep_kick(
            v, kick, B, qdt2m, inv_c2, 2, Val(4)
        ) == update_velocity_multistep(v, E, B, qdt2m, inv_c2, 2, Val(4))

        # Vector{Float64} fallback and length check
        vv = collect(v)
        Ev = collect(E)
        Bv = collect(B)
        rv = update_velocity_boris(vv, Ev, Bv, qdt2m)
        @test rv isa Vector{Float64}
        @test Tuple(rv) == update_velocity_boris(v, E, B, qdt2m)
        @test_throws DimensionMismatch update_velocity_boris([1.0, 2.0], Ev, Bv, qdt2m)
    end
end

using StaticArrays
using ForwardDiff
using LinearAlgebra: norm, ×

@testset "StaticArraysCore extension and physics parity" begin
    let u = SA[0.4, -0.3, 0.2],
            E = SA[0.05, -0.02, 0.01],
            B = SA[0.1, 0.2, 1.0],
            qdt2m = 0.05,
            inv_c2 = 1.0

        @test Base.get_extension(
            BorisPushersCore, :BorisPushersCoreStaticArraysCoreExt
        ) !== nothing

        for fn in (
                () -> update_velocity_boris(u, E, B, qdt2m),
                () -> update_velocity_boris(u, E, B, qdt2m, inv_c2),
                () -> update_velocity_vay(u, E, B, qdt2m, inv_c2),
                () -> update_velocity_higuera_cary(u, E, B, qdt2m, inv_c2),
                () -> update_velocity_multistep(u, E, B, qdt2m, 2, Val(4)),
                () -> update_velocity_multistep(u, E, B, qdt2m, inv_c2, 2, Val(4)),
            )
            res = fn()
            @test res isa SVector{3, Float64}
            @test @allocated(fn()) == 0
        end

        # Float32 SVector preservation and mixed-precision promotion
        u32 = SA[0.4f0, -0.3f0, 0.2f0]
        E32 = SA[0.05f0, -0.02f0, 0.01f0]
        B32 = SA[0.1f0, 0.2f0, 1.0f0]
        r32 = update_velocity_boris(u32, E32, B32, 0.05f0, 1.0f0)
        @test r32 isa SVector{3, Float32}
        @test @allocated(update_velocity_boris(u32, E32, B32, 0.05f0, 1.0f0)) == 0

        r_mix = update_velocity_boris(u32, E32, B32, 0.05, 1.0)
        @test r_mix isa SVector{3, Float64}
        @test @allocated(update_velocity_boris(u32, E32, B32, 0.05, 1.0)) == 0

        # Pure magnetic field conserves speed across all pushers
        E0 = SA[0.0, 0.0, 0.0]
        for p in (
                BorisPusher(), VayPusher(), HigueraCaryPusher(),
                MultistepBorisPusher{2}(; n = 3),
                MultistepBorisPusher{4}(; n = 3),
                MultistepBorisPusher{6}(; n = 3),
            )
            u_next = push_velocity(p, u, E0, B, qdt2m, inv_c2)
            @test norm(u_next) ≈ norm(u) rtol = 1.0e-14
        end

        # Force-free relativistic ExB cancellation for Vay and Higuera-Cary
        vd = 0.9
        γd = inv(sqrt(1.0 - vd^2))
        u_exb = SA[γd * vd, 0.0, 0.0]
        E_exb = SA[0.0, vd, 0.0]
        B_exb = SA[0.0, 0.0, 1.0]
        @test update_velocity_vay(u_exb, E_exb, B_exb, 0.25, 1.0) ≈ u_exb atol = 1.0e-14
        @test update_velocity_higuera_cary(u_exb, E_exb, B_exb, 0.25, 1.0) ≈
            u_exb atol = 1.0e-14

        # inv_c2 == 0 recovers non-relativistic Boris
        @test update_velocity_boris(u, E, B, qdt2m, 0.0) ==
            update_velocity_boris(u, E, B, qdt2m)

        # Small-angle Taylor branch (< 1e-4) vs trigonometric branch (>= 1e-4) continuity
        B_z = SA[0.0, 0.0, 1.0]
        u_small = update_velocity_multistep(u, E, B_z, 9.9999e-5, 1, Val(4))
        u_large = update_velocity_multistep(u, E, B_z, 1.00001e-4, 1, Val(4))
        @test u_small ≈ u_large rtol = 1.0e-4

        # ForwardDiff compatibility through all pushers
        for p in (
                BorisPusher(), VayPusher(), HigueraCaryPusher(),
                MultistepBorisPusher{4}(; n = 2),
            )
            jac = ForwardDiff.jacobian(
                x -> push_velocity(p, x, E, B, qdt2m, inv_c2), u
            )
            @test size(jac) == (3, 3)
            @test all(isfinite, jac)
        end
        d_nonrel = ForwardDiff.derivative(
            q -> update_velocity_boris(u, E, B, q)[1], qdt2m
        )
        @test isfinite(d_nonrel)
    end
end
