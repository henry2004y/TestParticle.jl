module test_canonical

using Test
using TestParticle
using TestParticle: ZeroField, canonical_hamiltonian, canonical_to_velocity,
    velocity_to_canonical
using TestParticle: trace_canonical_relativistic, trace_canonical_relativistic!
using OrdinaryDiffEq
using OrdinaryDiffEqSDIRK
using StaticArrays
using LinearAlgebra: norm

@testset "Canonical Form" begin
    @testset "Potential gradients" begin
        let
            phi(x, t) = x[1]^2 + 2 * x[2]^2
            A(x, t) = SA[0.0, 3.0 * x[1], 0.0]
            x0 = SA[1.0, 2.0, 0.0]
            grad_phi_ref = SA[2.0, 8.0, 0.0] # ∇ϕ = [2x₁, 4x₂, 0]
            grad_A_ref = SA[0.0 3.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0] # [i, j] = ∂A_j/∂x_i

            pf = prepare_canonical(; phi, A).pf
            @test pf.grad_phi(x0, 0.0) ≈ grad_phi_ref
            @test pf.grad_A(x0, 0.0) ≈ grad_A_ref

            # Given gradients of `x` only
            grad_phi(x) = SA[2 * x[1], 4 * x[2], 0.0]
            grad_A(x) = grad_A_ref
            pf_given = prepare_canonical(; phi, A, grad_phi, grad_A).pf
            @test pf_given.grad_phi(x0, 0.0) ≈ grad_phi_ref
            @test pf_given.grad_A(x0, 0.0) ≈ grad_A_ref

            # Absent potentials
            @test prepare_canonical(; A).pf.grad_phi isa ZeroField
            @test prepare_canonical(; phi).pf.grad_A isa ZeroField
        end
    end

    @testset "Non-Relativistic Landau Gauge" begin
        let
            q = 1.0
            m = 1.0
            B0 = 1.0
            Ω = q * B0 / m
            T_period = 2π / Ω

            A_landau(x) = SA[0.0, B0 * x[1], 0.0]
            param = prepare_canonical(; A = A_landau, q, m)

            xv0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
            u0 = velocity_to_canonical(xv0, param)

            # In Landau gauge, p_y = m vy + q A_y = 0 initially
            @test u0[5] ≈ 0.0 atol = 1.0e-15

            tspan = (0.0, 5 * T_period)
            dt = T_period / 40

            prob = TraceCanonicalProblem(u0, tspan, param)
            sol = solve(prob, ImplicitMidpoint(); dt = dt, adaptive = false)

            # 1. Exact conservation of cyclic momentum py to machine precision
            py_start = sol.u[1][5]
            py_end = sol.u[end][5]
            @test py_start ≈ py_end atol = 1.0e-14

            # 2. Energy conservation to machine precision with ImplicitMidpoint
            H_start = canonical_hamiltonian(sol.u[1], param)
            H_end = canonical_hamiltonian(sol.u[end], param)
            @test H_start ≈ H_end rtol = 1.0e-12

            # 3. Velocity conversion
            xv_end = canonical_to_velocity(sol.u[end], param)
            @test xv_end[1:3] == sol.u[end][1:3]
            @test norm(xv_end[4:6]) ≈ norm(xv0[4:6]) rtol = 1.0e-12

            # In-place mutable vector support
            prob_mut = TraceCanonicalProblem(Vector(u0), tspan, param)
            sol_mut = solve(prob_mut, ImplicitMidpoint(); dt = dt, adaptive = false)
            @test sol_mut.u[end] ≈ sol.u[end]
        end
    end

    @testset "Relativistic Landau Gauge" begin
        let
            q = 1.0
            m = 1.0
            c_val = 1.0
            B0 = 1.0
            Ω0 = q * B0 / m
            T_period = 2π / Ω0
            model = RelativisticCanonical()

            A_landau(x) = SA[0.0, B0 * x[1], 0.0]
            param = prepare_canonical(; A = A_landau, q, m, c = c_val)

            xv0 = SA[0.0, 0.0, 0.0, 0.6 * c_val, 0.0, 0.0]
            u0 = velocity_to_canonical(xv0, param; model)

            tspan = (0.0, 5 * T_period)
            dt = T_period / 50

            prob = TraceProblem{RelativisticCanonical}(u0, tspan, param)
            sol = solve(prob, ImplicitMidpoint(); dt = dt, adaptive = false)

            # Cyclic momentum py must be conserved to machine precision
            @test sol.u[1][5] ≈ sol.u[end][5] atol = 1.0e-14

            # Symplectic energy error is bounded
            H_start = canonical_hamiltonian(sol.u[1], param; model)
            H_end = canonical_hamiltonian(sol.u[end], param; model)
            @test (abs(H_end - H_start) / H_start) < 1.0e-3

            # Velocity recovery
            xv_end = canonical_to_velocity(sol.u[end], param; model)
            @test norm(xv_end[4:6]) ≈ norm(xv0[4:6]) rtol = 1.0e-3
            @test canonical_to_velocity(u0, param; model) ≈ xv0
        end
    end

    @testset "Electrostatic Harmonic Oscillator" begin
        let
            q = 1.0
            m = 1.0
            k = 4.0
            phi_harmonic(x, t) = 0.5 * k * x[1]^2

            param = prepare_canonical(; phi = phi_harmonic, q, m)

            x0 = SA[1.0, 0.0, 0.0]
            u0 = velocity_to_canonical([x0; SA[0.0, 0.0, 0.0]], param)

            ω = √(k * q / m) # ω = 2.0
            T_osc = 2π / ω
            tspan = (0.0, 2 * T_osc)
            dt = T_osc / 100

            prob = TraceCanonicalProblem(u0, tspan, param)
            sol = solve(prob, ImplicitMidpoint(); dt = dt, adaptive = false)

            # Energy should be conserved
            H_start = canonical_hamiltonian(sol.u[1], param)
            H_end = canonical_hamiltonian(sol.u[end], param)
            @test H_start ≈ H_end rtol = 1.0e-12

            # After integer periods, particle returns to x0
            @test sol.u[end][1:3] ≈ x0 rtol = 1.0e-3
        end
    end

    @testset "Remake keeps the model" begin
        let
            A(x) = SA[0.0, x[1], 0.0]
            param = prepare_canonical(; A, q = 1.0, m = 1.0, c = 1.0)
            u0 = velocity_to_canonical(SA[0.0, 0.0, 0.0, 0.5, 0.0, 0.0], param)
            tspan = (0.0, 1.0)

            prob = TraceProblem{RelativisticCanonical}(u0, tspan, param)
            @test remake(prob; tspan = (0.0, 2.0)).f.f === trace_canonical_relativistic

            prob_mut = TraceProblem{RelativisticCanonical}(Vector(u0), tspan, param)
            @test remake(prob_mut; tspan = (0.0, 2.0)).f.f === trace_canonical_relativistic!
        end
    end
end

end # module test_canonical
