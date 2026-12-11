module test_ad

using Test
using TestParticle
using TestParticle: AbstractDetector, PlaneDetector, DiskDetector, SphereDetector,
    trace_first_crossing, get_first_crossing, get_magnetic_properties,
    get_curvature_radius, cart2sph, full_to_gc, _to_gpu_grid
import TestParticle.ForwardDiff
using BorisPushers
using OrdinaryDiffEq
using OrdinaryDiffEqVerner
using Meshes
using StaticArrays
using KernelAbstractions: CPU

const _FD_H = 1.0e-6

struct _CustomRelParam{Q, E_T, B_T, C}
    q2m::Q
    E::E_T
    B::B_T
    c::C
end

function _fd_deriv(f, x::Real; h::Real = _FD_H)
    return (f(x + h) - f(x - h)) / (2 * h)
end

function _trace_crossing_allocs(u0, p, tspan, dt, det, alg)
    trace_first_crossing(u0, p, tspan, dt, det, alg)
    return @allocated trace_first_crossing(u0, p, tspan, dt, det, alg)
end

@testset "Automatic Differentiation and Detectors" begin
    @testset "Boris pushers ForwardDiff vs finite differences" begin
        let E_fn(r, t) = SA[0.1 * r[1], 0.2, 0.0],
                B_fn(B0) = (r, t) -> SA[0.0, 0.0, B0 * (1.0 + 0.05 * r[1])],
                u0_base = SA[0.1, -0.2, 0.0, 0.6, 0.3, 0.1],
                tspan = (0.0, 0.5),
                dt = 0.025

            for alg in (
                    Boris(),
                    MultistepBoris2(; n = 2),
                    MultistepBoris4(; n = 2),
                    Vay(),
                    HigueraCary(),
                    AdaptiveBoris(; safety = 0.05),
                    AdaptiveVay(; safety = 0.05),
                    AdaptiveHigueraCary(; safety = 0.05),
                )
                # Derivative w.r.t. initial state component
                f_u0(vx0) = begin
                    u0 = SA[u0_base[1], u0_base[2], u0_base[3], vx0, u0_base[5], u0_base[6]]
                    p = prepare(; E = E_fn, B = B_fn(1.0), q = 1.0, m = 1.0, c = 2.0)
                    prob = TraceProblem{RelativisticOrbit}(u0, tspan, p)
                    sol = solve(prob, alg; dt, save_everystep = false, save_start = false)
                    return sol.u[end][1]
                end
                ad_u0 = ForwardDiff.derivative(f_u0, u0_base[4])
                fd_u0 = _fd_deriv(f_u0, u0_base[4])
                # Adaptive controllers keep step sizes primal (`SciMLBase.value`), so FD
                # also sees O(dt^2) step-size noise while AD differentiates at fixed dt.
                tol_u0 = BorisPushers.SciMLBase.isadaptive(alg) ? 1.0e-3 : 1.0e-5
                @test ad_u0 ≈ fd_u0 rtol = tol_u0

                # Derivative w.r.t. magnetic field parameter B0
                f_B0(B0) = begin
                    p = prepare(; E = E_fn, B = B_fn(B0), q = 1.0, m = 1.0, c = 2.0)
                    prob = TraceProblem{RelativisticOrbit}(u0_base, tspan, p)
                    sol = solve(prob, alg; dt, save_everystep = false, save_start = false)
                    return sol.u[end][2]
                end
                ad_B0 = ForwardDiff.derivative(f_B0, 1.0)
                fd_B0 = _fd_deriv(f_B0, 1.0)
                if BorisPushers.SciMLBase.isadaptive(alg)
                    @test ad_B0 ≈ fd_B0 rtol = 0.05
                else
                    @test ad_B0 ≈ fd_B0 rtol = 1.0e-5
                end
            end

            # Derivative w.r.t. dt (with fixed step count) and q, c
            f_dt(h) = begin
                p = prepare(; E = E_fn, B = B_fn(1.0), q = 1.0, m = 1.0, c = 2.0)
                prob = TraceProblem{RelativisticOrbit}(u0_base, (0.0, 20 * h), p)
                sol = solve(
                    prob, Boris(); dt = h, save_everystep = false, save_start = false
                )
                return sol.u[end][1]
            end
            @test ForwardDiff.derivative(f_dt, 0.025) ≈
                _fd_deriv(f_dt, 0.025; h = 1.0e-7) rtol = 1.0e-4

            f_q(q_val) = begin
                p = prepare(; E = E_fn, B = B_fn(1.0), q = q_val, m = 1.0, c = 2.0)
                prob = TraceProblem{RelativisticOrbit}(u0_base, tspan, p)
                sol = solve(prob, Vay(); dt, save_everystep = false, save_start = false)
                return sol.u[end][4]
            end
            @test ForwardDiff.derivative(f_q, 1.0) ≈ _fd_deriv(f_q, 1.0) rtol = 1.0e-5

            f_c(c_val) = begin
                p = prepare(; E = E_fn, B = B_fn(1.0), q = 1.0, m = 1.0, c = c_val)
                prob = TraceProblem{RelativisticOrbit}(u0_base, tspan, p)
                sol = solve(
                    prob, HigueraCary(); dt, save_everystep = false, save_start = false
                )
                return sol.u[end][1]
            end
            @test ForwardDiff.derivative(f_c, 2.0) ≈ _fd_deriv(f_c, 2.0) rtol = 1.0e-5
        end
    end

    @testset "Boris callbacks with StaticArray u0 and diagnostics" begin
        let p_cb = prepare(;
                E = (r, t) -> SA[0.1 * r[1], 0.2, 0.0],
                B = (r, t) -> SA[0.0, 0.0, 1.0],
                q = 1.0, m = 1.0
            ),
                p_cb_rel = prepare(;
                E = (r, t) -> SA[0.1 * r[1], 0.2, 0.0],
                B = (r, t) -> SA[0.0, 0.0, 1.0],
                q = 1.0, m = 1.0, c = 2.0
            ),
                cb_noop = OrdinaryDiffEq.DiscreteCallback(
                (u, t, integ) -> false, integ -> nothing
            ),
                cb_term = OrdinaryDiffEq.DiscreteCallback(
                (u, t, integ) -> t >= 0.25, OrdinaryDiffEq.terminate!
            )

            sol_ip = solve(
                TraceProblem([0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 0.5), p_cb),
                Boris(); dt = 0.05, callback = cb_noop
            )
            @test length(get_fields(sol_ip)[1]) == length(sol_ip.t)
            @test length(get_work_rates(sol_ip)) == length(sol_ip.t)

            sol_rel_ip = solve(
                TraceProblem{RelativisticOrbit}(
                    [0.0, 0.0, 0.0, 0.5, 0.0, 0.0], (0.0, 0.5), p_cb_rel
                ),
                Vay(); dt = 0.05, callback = cb_noop
            )
            @test length(get_fields(sol_rel_ip)[1]) == length(sol_rel_ip.t)
            @test length(get_work_rates(sol_rel_ip)) == length(sol_rel_ip.t)

            sol_sa = solve(
                TraceProblem(SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], (0.0, 0.5), p_cb),
                Boris(); dt = 0.05, callback = cb_term
            )
            @test sol_sa.retcode == BorisPushers.SciMLBase.ReturnCode.Terminated
            @test sol_sa.t[end] ≈ 0.25
        end
    end

    @testset "Zero-field B = 0 smooth derivatives (no 0/0 NaN)" begin
        let E_const(r, t) = SA[0.2, -0.1, 0.0],
                B_zero(r, t) = SA[0.0, 0.0, 0.0],
                u0 = SA[0.0, 0.0, 0.0, 0.5, 0.1, 0.0],
                tspan = (0.0, 0.2),
                dt = 0.05

            for alg in (Vay(), HigueraCary(), MultistepBoris4(; n = 2))
                f_u(vx0) = begin
                    u = SA[0.0, 0.0, 0.0, vx0, 0.1, 0.0]
                    p = prepare(; E = E_const, B = B_zero, q = 1.0, m = 1.0, c = 2.0)
                    prob = TraceProblem{RelativisticOrbit}(u, tspan, p)
                    sol = solve(prob, alg; dt, save_everystep = false, save_start = false)
                    return sol.u[end][1]
                end
                d_u = ForwardDiff.derivative(f_u, 0.5)
                @test isfinite(d_u)
                @test d_u ≈ _fd_deriv(f_u, 0.5) rtol = 1.0e-6

                f_b(b0) = begin
                    B_pert(r, t) = SA[0.0, 0.0, b0]
                    p = prepare(; E = E_const, B = B_pert, q = 1.0, m = 1.0, c = 2.0)
                    prob = TraceProblem{RelativisticOrbit}(u0, tspan, p)
                    sol = solve(prob, alg; dt, save_everystep = false, save_start = false)
                    return sol.u[end][2]
                end
                d_b = ForwardDiff.derivative(f_b, 0.0)
                @test isfinite(d_b)
                @test d_b ≈ _fd_deriv(f_b, 0.0) rtol = 1.0e-5
            end
        end
    end

    @testset "EnsembleKernel ForwardDiff" begin
        let E_fn(r, t) = SA[0.0, 0.1, 0.0],
                u0 = SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
                tspan = (0.0, 0.5),
                dt = 0.05

            f_ens_B(B0) = begin
                p = prepare(; E = E_fn, B = r -> SA[0.0, 0.0, B0], q = 1.0, m = 1.0)
                prob = TraceProblem(u0, tspan, p)
                sols = solve(prob, Boris(), CPU(); dt, trajectories = 2, saveat = 0.25)
                return sols.u[1].u[end][1] + sols.u[2].u[end][2]
            end
            @test ForwardDiff.derivative(f_ens_B, 1.0) ≈
                _fd_deriv(f_ens_B, 1.0) rtol = 1.0e-5

            f_ens_raw(B0) = begin
                p = prepare(; E = E_fn, B = r -> SA[0.0, 0.0, B0], q = 1.0, m = 1.0)
                prob = TraceProblem(u0, tspan, p)
                raw = solve(
                    prob, Boris(), CPU();
                    dt, trajectories = 2, raw_output = true, save_everystep = false
                )
                return raw.u[1, 1, end]
            end
            @test ForwardDiff.derivative(f_ens_raw, 1.0) ≈
                _fd_deriv(f_ens_raw, 1.0) rtol = 1.0e-5

            # prob_func introducing Dual
            f_ens_pf(vx0) = begin
                p = prepare(; E = E_fn, B = r -> SA[0.0, 0.0, 1.0], q = 1.0, m = 1.0)
                prob = TraceProblem(u0, tspan, p)
                pf = (pr, ctx) -> remake(
                    pr; u0 = SA[0.0, 0.0, 0.0, vx0 * ctx.sim_id, 0.0, 0.0]
                )
                eprob = EnsembleProblem(prob; prob_func = pf)
                sols = solve(eprob, Boris(), CPU(); dt, trajectories = 2)
                return sols.u[2].u[end][1]
            end
            @test ForwardDiff.derivative(f_ens_pf, 1.0) ≈
                _fd_deriv(f_ens_pf, 1.0) rtol = 1.0e-5

            # prob_func introducing Dual only on i > 1 (small serial & large threaded)
            f_ens_pf_late(vx0, n_traj) = begin
                p = prepare(; E = E_fn, B = r -> SA[0.0, 0.0, 1.0], q = 1.0, m = 1.0)
                prob = TraceProblem(u0, tspan, p)
                target = n_traj ÷ 2 + 1
                pf = (pr, ctx) -> ctx.sim_id == target ?
                    remake(pr; u0 = SA[0.0, 0.0, 0.0, vx0, 0.0, 0.0]) : pr
                eprob = EnsembleProblem(prob; prob_func = pf)
                sols = solve(eprob, Boris(), CPU(); dt, trajectories = n_traj)
                return sols.u[target].u[end][1]
            end
            @test ForwardDiff.derivative(vx -> f_ens_pf_late(vx, 4), 1.0) ≈
                _fd_deriv(vx -> f_ens_pf_late(vx, 4), 1.0) rtol = 1.0e-5
            @test ForwardDiff.derivative(vx -> f_ens_pf_late(vx, 1200), 1.0) ≈
                _fd_deriv(vx -> f_ens_pf_late(vx, 1200), 1.0) rtol = 1.0e-5

            # prob.u0 placeholder never evaluated when prob_func / matrix u0 overrides it
            f_ens_placeholder(B0) = begin
                B_guarded(r, t) = r[1] < 0.5 ?
                    throw(ErrorException("placeholder prob.u0 evaluated")) :
                    SA[0.0, 0.0, B0]
                p = prepare(; E = E_fn, B = B_guarded, q = 1.0, m = 1.0)
                prob = TraceProblem(SA[0.0, 0.0, 0.0, 0.0, 0.0, 0.0], tspan, p)
                pf = (pr, ctx) -> remake(
                    pr; u0 = SA[1.0, 0.0, 0.0, 1.0, 0.0, 0.0]
                )
                eprob = EnsembleProblem(prob; prob_func = pf)
                sols = solve(eprob, Boris(), CPU(); dt, trajectories = 2)
                return sols.u[1].u[end][2]
            end
            @test ForwardDiff.derivative(f_ens_placeholder, 1.0) ≈
                _fd_deriv(f_ens_placeholder, 1.0) rtol = 1.0e-5

            # Matrix u0 stays unmutated even with raw_output or Dual widening
            u0_mat = [1.0 0.0 0.0 1.0 0.0 0.0; 2.0 0.0 0.0 1.0 0.0 0.0]
            u0_mat_orig = copy(u0_mat)
            f_ens_mat(B0) = begin
                p = prepare(; E = E_fn, B = r -> SA[0.0, 0.0, B0], q = 1.0, m = 1.0)
                prob = TraceProblem(u0, tspan, p)
                raw = solve(
                    prob, Boris(), CPU();
                    dt, trajectories = 2, u0 = u0_mat, raw_output = true,
                    save_everystep = false
                )
                return raw.u[1, 1, end]
            end
            @test ForwardDiff.derivative(f_ens_mat, 1.0) ≈
                _fd_deriv(f_ens_mat, 1.0) rtol = 1.0e-5
            @test u0_mat == u0_mat_orig

            # EnsembleKernel with Any[...] field return & branching Dual on later particles
            p_any = prepare(;
                E = (r, t) -> Any[0.0, 0.0, 0.0],
                B = (r, t) -> Any[0.0, 0.0, 1.0],
                q = 1.0, m = 1.0
            )
            sol_any = solve(TraceProblem(u0, tspan, p_any), Boris(), CPU(); dt, trajectories = 2)
            @test length(sol_any.u) == 2

            f_ens_branch_B(B0) = begin
                B_br(r, t) = r[1] > 1.0 ? SA[0.0, 0.0, B0] : SA[0.0, 0.0, 1.0]
                p = prepare(; E = E_fn, B = B_br, q = 1.0, m = 1.0)
                u0_br = [0.0 0.0 0.0 1.0 0.0 0.0; 2.0 0.0 0.0 1.0 0.0 0.0]
                sols = solve(
                    TraceProblem(u0, tspan, p), Boris(), CPU();
                    dt, trajectories = 2, u0 = u0_br
                )
                return sols.u[2].u[end][2]
            end
            @test ForwardDiff.derivative(f_ens_branch_B, 1.0) ≈
                _fd_deriv(f_ens_branch_B, 1.0) rtol = 1.0e-5

            # Dynamic Core.Box / Ref{Any} field capturing Dual on i == 2 only
            f_ens_dyn_box(B0) = begin
                box = Ref{Any}(B0)
                B_dyn(r, t) = r[1] > 1.0 ? SA[0.0, 0.0, box[]] : SA[0.0, 0.0, 1.0]
                p = prepare(; E = E_fn, B = B_dyn, q = 1.0, m = 1.0)
                u0_br = [0.0 0.0 0.0 1.0 0.0 0.0; 2.0 0.0 0.0 1.0 0.0 0.0]
                sols = solve(
                    TraceProblem(u0, tspan, p), Boris(), CPU();
                    dt, trajectories = 2, u0 = u0_br
                )
                return sols.u[2].u[end][2]
            end
            @test ForwardDiff.derivative(f_ens_dyn_box, 1.0) ≈
                _fd_deriv(f_ens_dyn_box, 1.0) rtol = 1.0e-5
        end
    end

    @testset "ODE, Canonical, and GuidingCenter ForwardDiff" begin
        let B_fn(B0) = r -> SA[0.0, 0.0, B0 * (1.0 + 0.1 * r[1])],
                u0_fo = SA[0.0, 0.0, 0.0, 1.0, 0.2, 0.0],
                tspan = (0.0, 0.5)

            f_fo(B0) = begin
                p = prepare(; B = B_fn(B0), q = 1.0, m = 1.0)
                sol = solve(TraceProblem(u0_fo, tspan, p), Tsit5(); reltol = 1.0e-8)
                return sol.u[end][1]
            end
            @test ForwardDiff.derivative(f_fo, 1.0) ≈ _fd_deriv(f_fo, 1.0) rtol = 1.0e-4

            # Canonical
            f_can(A0) = begin
                p = prepare_canonical(;
                    A = r -> SA[0.0, A0 * r[1], 0.0], q = 1.0, m = 1.0, c = 10.0
                )
                u0_c = TestParticle.velocity_to_canonical(u0_fo, p)
                sol = solve(TraceCanonicalProblem(u0_c, tspan, p), Vern7(); reltol = 1.0e-8)
                return sol.u[end][1]
            end
            @test ForwardDiff.derivative(f_can, 1.0) ≈ _fd_deriv(f_can, 1.0) rtol = 1.0e-4

            # GuidingCenter with explicit dt and automatic dt
            p_gc0 = prepare(; B = B_fn(1.0), q = 1.0, m = 1.0)
            u0_gc = full_to_gc(u0_fo, p_gc0)
            f_gc_B(B0) = begin
                p = prepare(; B = B_fn(B0), q = 1.0, m = 1.0)
                sol = solve(TraceGCProblem(u0_gc, tspan, p), Vern7(); reltol = 1.0e-8)
                return sol.u[end][2]
            end
            @test ForwardDiff.derivative(f_gc_B, 1.0) ≈ _fd_deriv(f_gc_B, 1.0) rtol = 1.0e-4

            f_gc_dt(h) = begin
                sol = solve(
                    TraceGCProblem(u0_gc, (0.0, 10 * h), p_gc0), Vern7();
                    dt = h, adaptive = false
                )
                return sol.u[end][2]
            end
            @test ForwardDiff.derivative(f_gc_dt, 0.05) ≈
                _fd_deriv(f_gc_dt, 0.05; h = 1.0e-7) rtol = 1.0e-4

            # Full-orbit 6-vector u0 converted inside TraceGCProblem with Dual in B
            f_gc_fo(B0) = begin
                p = prepare(; B = B_fn(B0), q = 1.0, m = 1.0)
                sol = solve(TraceGCProblem(u0_fo, tspan, p), Vern7(); reltol = 1.0e-8)
                return sol.u[end][2]
            end
            @test ForwardDiff.derivative(f_gc_fo, 1.0) ≈
                _fd_deriv(f_gc_fo, 1.0) rtol = 1.0e-4

            # Dual tspan with automatic dt === nothing in TraceGCProblem
            f_gc_tspan(t1) = begin
                sol = solve(
                    TraceGCProblem(u0_gc, (0.0, t1), p_gc0), Vern7(); reltol = 1.0e-8
                )
                return sol.u[end][1]
            end
            @test ForwardDiff.derivative(f_gc_tspan, 0.5) ≈
                _fd_deriv(f_gc_tspan, 0.5) rtol = 1.0e-4

            f_gc_tspan0(t0) = begin
                sol = solve(
                    TraceGCProblem(u0_gc, (t0, 0.5), p_gc0), Vern7(); reltol = 1.0e-8
                )
                return sol.u[end][1]
            end
            @test ForwardDiff.derivative(f_gc_tspan0, 0.0) ≈
                _fd_deriv(f_gc_tspan0, 0.0) rtol = 1.0e-4
        end
    end

    @testset "AdaptiveHybrid ForwardDiff w.r.t. u0 and B0" begin
        let alg = AdaptiveHybrid(; dtmax = 1.0e-3, threshold = 0.1),
                B_fn(B0) = r -> SA[0.0, 0.0, B0 * (1.0 + 0.1 * r[1]^2)],
                u0 = SA[0.0, 0.0, 0.0, 1.0e5, 0.0, 0.0],
                tspan = (0.0, 1.0e-2)

            f_u(x) = begin
                p = prepare(; B = B_fn(1.0e-5), species = Proton)
                u = SA[x, 0.0, 0.0, 1.0e5, 0.0, 0.0]
                return solve(TraceProblem(u, tspan, p), alg).u[1].u[end][1]
            end
            @test ForwardDiff.derivative(f_u, 0.0) ≈
                _fd_deriv(f_u, 0.0; h = 1.0e-4) rtol = 1.0e-4

            f_b(B0) = begin
                p = prepare(; B = B_fn(B0), species = Proton)
                return solve(TraceProblem(u0, tspan, p), alg).u[1].u[end][1]
            end
            @test ForwardDiff.derivative(f_b, 1.0e-5) ≈
                _fd_deriv(f_b, 1.0e-5; h = 1.0e-10) rtol = 1.0e-4

            f_t(t_end) = begin
                p = prepare(; B = B_fn(1.0e-5), species = Proton)
                return solve(TraceProblem(u0, (zero(t_end), t_end), p), alg).u[1].u[end][1]
            end
            @test ForwardDiff.derivative(f_t, 1.0e-2) ≈
                _fd_deriv(f_t, 1.0e-2; h = 1.0e-6) rtol = 1.0e-4

            # Dual propagation must keep the exact same GC/FO mode sequence as primal
            alg_adia = AdaptiveHybrid(;
                dtmax = 1.0e-3, threshold = 0.1, save_adiabaticity = true
            )
            sol_primal = solve(
                TraceProblem(u0, tspan, prepare(; B = B_fn(1.0e-5), species = Proton)),
                alg_adia
            ).u[1]
            modes_du = Ref{Vector{Symbol}}()
            vals_du = Ref{SVector{6, Float64}}()
            ForwardDiff.derivative(0.0) do x
                p = prepare(; B = B_fn(1.0e-5), species = Proton)
                u = SA[x, 0.0, 0.0, 1.0e5, 0.0, 0.0]
                sol = solve(TraceProblem(u, tspan, p), alg_adia).u[1]
                modes_du[] = sol.stats.adiabaticity.mode
                vals_du[] = ForwardDiff.value.(sol.u[end])
                return sol.u[end][1]
            end
            @test modes_du[] == sol_primal.stats.adiabaticity.mode
            @test vals_du[] ≈ sol_primal.u[end]

            modes_db = Ref{Vector{Symbol}}()
            vals_db = Ref{SVector{6, Float64}}()
            ForwardDiff.derivative(1.0e-5) do B0
                p = prepare(; B = B_fn(B0), species = Proton)
                sol = solve(TraceProblem(u0, tspan, p), alg_adia).u[1]
                modes_db[] = sol.stats.adiabaticity.mode
                vals_db[] = ForwardDiff.value.(sol.u[end])
                return sol.u[end][1]
            end
            @test modes_db[] == sol_primal.stats.adiabaticity.mode
            @test vals_db[] ≈ sol_primal.u[end]

            # AdaptiveHybrid multi-trajectory placeholder safety, trajectories = 0, & Dual tspan
            @test let B_guard(r, t) = r[1] < 0.0 ?
                    throw(DomainError(r[1], "placeholder prob.u0 evaluated")) :
                    SA[0.0, 0.0, 1.0],
                    p_g = prepare(; B = B_guard, species = Proton),
                    calls = zeros(Int, 4)
                pf = (pr, ctx) -> (
                    calls[ctx.sim_id] += 1;
                    remake(pr; u0 = SA[1.0 + 0.1 * ctx.sim_id, 0.0, 0.0, 1.0e4, 0.0, 0.0])
                )
                prob_g = TraceProblem(
                    SA[-1.0, 0.0, 0.0, 1.0e4, 0.0, 0.0], (0.0, 1.0e-5), p_g;
                    prob_func = pf
                )
                alg_h = AdaptiveHybrid(; threshold = 0.1, dtmax = 1.0e-6)
                s_ser = solve(prob_g, alg_h, EnsembleSerial(); trajectories = 4)
                s_thr = solve(prob_g, alg_h, EnsembleThreads(); trajectories = 4)
                all(==(2), calls) &&
                    length(s_ser.u) == 4 && length(s_thr.u) == 4 &&
                    s_ser.u[4].u[end] ≈ s_thr.u[4].u[end]
            end

            @test let alg_h = AdaptiveHybrid(; threshold = 0.1, dtmax = 1.0e-6)
                f_hyb_ens_t(tf) = begin
                    p = prepare(; B = (r, t) -> SA[0.0, 0.0, 1.0], species = Proton)
                    prob = TraceProblem(
                        SA[0.0, 0.0, 0.0, 1.0e4, 0.0, 0.0], (zero(tf), tf), p
                    )
                    sols = solve(prob, alg_h, EnsembleThreads(); trajectories = 2)
                    return sols.u[2].u[end][1]
                end
                isapprox(
                    ForwardDiff.derivative(f_hyb_ens_t, 1.0e-5),
                    _fd_deriv(f_hyb_ens_t, 1.0e-5; h = 1.0e-11);
                    rtol = 1.0e-4,
                )
            end

            @test let alg_h = AdaptiveHybrid(; threshold = 0.1, dtmax = 1.0e-6)
                f_hyb_late_dual(vx0) = begin
                    p = prepare(; B = (r, t) -> SA[0.0, 0.0, 1.0], species = Proton)
                    pf = (pr, ctx) -> ctx.sim_id == 2 ?
                        remake(pr; u0 = SA[0.0, 0.0, 0.0, vx0, 0.0, 0.0]) : pr
                    prob = TraceProblem(
                        SA[0.0, 0.0, 0.0, 1.0e4, 0.0, 0.0], (0.0, 1.0e-5), p;
                        prob_func = pf
                    )
                    sols = solve(prob, alg_h, EnsembleThreads(); trajectories = 2)
                    return sols.u[2].u[end][1]
                end
                isapprox(
                    ForwardDiff.derivative(f_hyb_late_dual, 1.0e4),
                    _fd_deriv(f_hyb_late_dual, 1.0e4; h = 1.0e-1);
                    rtol = 1.0e-4,
                )
            end
        end
    end

    @testset "GPUGrid spatial ForwardDiff" begin
        let x = 0.0:1.0:4.0, y = 0.0:1.0:4.0, z = 0.0:1.0:4.0
            B_arr = zeros(3, length(x), length(y), length(z))
            for k in eachindex(z), j in eachindex(y), i in eachindex(x)
                B_arr[1, i, j, k] = 2.0 * x[i]
                B_arr[2, i, j, k] = -3.0 * y[j]
                B_arr[3, i, j, k] = 1.0 + 4.0 * z[k]
            end
            fi = build_interpolator(B_arr, (x, y, z); bc = TestParticle.ClampExtrap())
            g = _to_gpu_grid(fi, CPU())
            J = ForwardDiff.jacobian(r -> g(r), SA[1.5, 2.5, 3.5])
            @test J ≈ SA[2.0 0.0 0.0; 0.0 -3.0 0.0; 0.0 0.0 4.0] rtol = 1.0e-12

            # Non-uniform grid
            x_nu = [0.0, 0.5, 2.0, 4.0]
            B_nu = [SA[xi, 0.0, 1.0] for xi in x_nu, _ in y, _ in z]
            fi_nu = build_interpolator(
                B_nu, (x_nu, y, z);
                gridtype = TestParticle.RectilinearGrid, bc = TestParticle.FillExtrap(NaN)
            )
            g_nu = _to_gpu_grid(fi_nu, CPU())
            J_nu = ForwardDiff.jacobian(r -> g_nu(r), SA[1.0, 2.0, 2.0])
            @test J_nu[1, 1] ≈ 1.0 rtol = 1.0e-12
            # Outside FillExtrap returns NaN with finite (zero) partials
            J_oob = ForwardDiff.jacobian(r -> g_nu(r), SA[-1.0, 2.0, 2.0])
            @test all(isnan, g_nu(SA[-1.0, 2.0, 2.0]))
            @test all(iszero, J_oob)

            @test TestParticle._primal_float(1) === 1.0
            @test TestParticle._primal_float(1 // 2) === 0.5
            @test TestParticle._primal_float(ForwardDiff.Dual(1.5, 1.0)) === 1.5
        end
    end

    @testset "field_geometry and cart2sph AD at singularities" begin
        let B_null(r, t) = SA[0.0, 0.0, 0.0],
                B_curl(r, t) = SA[-r[2], r[1], 1.0]

            @test isfinite(
                ForwardDiff.derivative(
                    x -> get_magnetic_properties(SA[x, 0.0, 0.0], 0.0, B_null).Bmag, 0.0
                )
            )
            @test isfinite(
                ForwardDiff.derivative(
                    x -> get_curvature_radius(SA[x, 0.0, 0.0], 0.0, B_null), 0.0
                )
            )
            @test ForwardDiff.derivative(
                x -> get_curvature_radius(SA[x, 0.0, 0.0], 0.0, B_curl), 2.0
            ) ≈ _fd_deriv(
                x -> get_curvature_radius(SA[x, 0.0, 0.0], 0.0, B_curl), 2.0
            ) rtol = 1.0e-5
            @test isfinite(
                ForwardDiff.derivative(
                    x -> TestParticle.get_adiabaticity(
                        SA[x, 0.0, 0.0], B_curl, 1.0, 1.0, 0.0; vpar = 1.0
                    ),
                    2.0
                )
            )

            J_sph_zero = ForwardDiff.jacobian(
                r -> cart2sph(r[1], r[2], r[3]), SA[0.0, 0.0, 0.0]
            )
            @test all(isfinite, J_sph_zero)
            J_sph = ForwardDiff.jacobian(r -> cart2sph(r[1], r[2], r[3]), SA[1.0, 2.0, 3.0])
            @test J_sph[:, 1] ≈ [
                ForwardDiff.derivative(
                    x -> cart2sph(x, 2.0, 3.0)[i], 1.0
                ) for i in 1:3
            ]
            @test cart2sph(1.0e-200, 1.0e-200, 1.0e-200)[1] ≈ sqrt(3) * 1.0e-200
            @test cart2sph(1.0e200, 1.0e200, 1.0e200)[1] ≈ sqrt(3) * 1.0e200
            @test cart2sph(0.0, 0.0, 0.0) == SA[0.0, 0.0, 0.0]
        end
    end

    @testset "ErasedField rejects Dual parameters" begin
        let d = ForwardDiff.Dual(1.0, 1.0),
                arr_sv = [SA[d, 0.0, 0.0]],
                arr_any = Any[d]

            @test_throws ArgumentError TestParticle.ErasedField(r -> SA[0.0, 0.0, d])
            @test_throws ArgumentError prepare(; B = r -> SA[0.0, 0.0, d], erased = true)
            @test_throws ArgumentError TestParticle.ErasedField(r -> arr_sv[1])
            @test_throws ArgumentError TestParticle.ErasedField(
                r -> SA[0.0, 0.0, arr_any[1]]
            )
        end
    end

    @testset "TestParticle solve callback merging and mutable Vector u0" begin
        let p = prepare(;
                E = (r, t) -> SA[0.0, 0.0, 0.0],
                B = (r, t) -> SA[0.0, 0.0, 1.0],
                q = 1.0, m = 1.0
            ),
                u0_vec = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
                kicked = Ref(false)

            cb = DiscreteCallback(
                (u, t, integrator) -> !kicked[] && t >= 0.5,
                function (integrator)
                    kicked[] = true
                    integrator.u[4] = -integrator.u[4]
                    return
                end
            )
            prob = TraceProblem(u0_vec, (0.0, 1.0), p)
            sol = solve(
                prob, Boris();
                dt = 0.05, callback = cb, isoutside = (u, pr, t) -> u[1] > 10.0
            )
            @test kicked[]
            @test sol.retcode == TestParticle.ReturnCode.Success
        end
    end

    @testset "Detectors and differentiable zero-storage backward Liouville" begin
        let plane = PlaneDetector(SA[3.0, 0.0, 0.0], SA[1.0, 0.0, 0.0]),
                disk = DiskDetector(SA[3.0, 0.0, 0.0], SA[1.0, 0.0, 0.0], 2.0),
                sphere = SphereDetector(SA[0.0, 0.0, 0.0], 3.0)

            @test isbits(plane)
            @test isbits(disk)
            @test isbits(sphere)

            p = prepare(;
                E = (r, t) -> SA[0.0, 0.0, 0.0],
                B = (r, t) -> SA[0.0, 0.0, 0.1],
                q = 1.0, m = 1.0
            )
            u0 = SA[0.0, 0.0, 0.0, 2.0, 0.2, 0.0]
            tspan = (0.0, 5.0)
            dt = 0.05

            st_plane = trace_first_crossing(u0, p, tspan, dt, plane, Boris())
            @test !any(isnan, st_plane)
            @test st_plane[1] ≈ 3.0 atol = 1.0e-12

            # Zero heap allocation check (including Int tspan)
            @test _trace_crossing_allocs(u0, p, tspan, dt, plane, Boris()) == 0
            @test _trace_crossing_allocs(u0, p, (0, 5), dt, plane, Boris()) == 0
            @test _trace_crossing_allocs(u0, p, tspan, dt, disk, Boris()) == 0
            @test _trace_crossing_allocs(u0, p, tspan, dt, sphere, Boris()) == 0
            @test_throws ArgumentError trace_first_crossing(
                u0, p, tspan, 0.0, plane, Boris()
            )

            # External force F is supported; low-level param without :F also works
            p_forced = prepare(;
                B = (r, t) -> SA[0.0, 0.0, 0.1], F = r -> SA[1.0, 0.0, 0.0]
            )
            st_forced = trace_first_crossing(u0, p_forced, tspan, dt, plane, Boris())
            @test all(isfinite, st_forced)
            @test st_forced[1] ≈ 3.0 atol = 1.0e-12
            @test st_forced[4] > st_plane[4]
            p_nof = (;
                q2m = 1.0, E = (r, t) -> SA[0.0, 0.0, 0.0],
                B = (r, t) -> SA[0.0, 0.0, 0.1],
            )
            @test trace_first_crossing(u0, p_nof, tspan, dt, plane, Boris()) ≈ st_plane

            # Electron-scale small tspan remainder step is not skipped by floor tol
            p_free = (;
                q2m = 1.0, E = (r, t) -> SA[0.0, 0.0, 0.0],
                B = (r, t) -> SA[0.0, 0.0, 0.0],
            )
            st_tiny = trace_first_crossing(
                SA[0.0, 0.0, 0.0, 1.0e15, 0.0, 0.0], p_free, (0.0, 1.5e-15), 1.0e-15,
                PlaneDetector(SA[1.2, 0.0, 0.0], SA[1.0, 0.0, 0.0]), Boris()
            )
            @test st_tiny[1] ≈ 1.2 atol = 1.0e-12

            # SphereDetector exact segment-sphere intersection & signed distance safety
            @test all(
                isfinite,
                ForwardDiff.jacobian(
                    r -> SA[TestParticle._detector_signed_distance(r, sphere)],
                    SA[0.0, 0.0, 0.0]
                )
            )
            @test ForwardDiff.derivative(
                R -> TestParticle._detector_signed_distance(
                    SA[0.0, 0.0, 0.0], SphereDetector(SA[0.0, 0.0, 0.0], R)
                ),
                3.0
            ) == -1.0
            @test TestParticle._detector_signed_distance(
                SA[3.0e-200, 4.0e-200, 0.0], SphereDetector(SA[0.0, 0.0, 0.0], 1.0e-200)
            ) ≈ 4.0e-200
            @test TestParticle._detector_signed_distance(
                SA[3.0e200, 4.0e200, 0.0], SphereDetector(SA[0.0, 0.0, 0.0], 1.0e200)
            ) ≈ 4.0e200

            # SphereDetector crossing at extreme scales (1e-200 and 1e200) and Dual radius
            let sph_tiny = SphereDetector(SA[0.0, 0.0, 0.0], 1.0e-200),
                    sph_huge = SphereDetector(SA[0.0, 0.0, 0.0], 1.0e200)
                st_tiny_sph = trace_first_crossing(
                    SA[0.5e-200, 0.0, 0.0, 1.0e-200, 0.0, 0.0], p_free,
                    (0.0, 1.0), 1.0, sph_tiny, Boris()
                )
                @test st_tiny_sph[1] ≈ 1.0e-200
                st_huge_sph = trace_first_crossing(
                    SA[0.5e200, 0.0, 0.0, 1.0e200, 0.0, 0.0], p_free,
                    (0.0, 1.0), 1.0, sph_huge, Boris()
                )
                @test st_huge_sph[1] ≈ 1.0e200
            end

            # Perpendicular-distance SphereDetector avoids cancellation on long grazing misses
            let sph_unit = SphereDetector(SA[0.0, 0.0, 0.0], 1.0)
                st_miss = trace_first_crossing(
                    SA[-1.0e9, 2.0, 0.0, 1.0e9, 0.0, 0.0], p_free,
                    (0.0, 2.0), 2.0, sph_unit, Boris()
                )
                @test all(isnan, st_miss)
                st_hit = trace_first_crossing(
                    SA[-1.0e9, 0.5, 0.0, 1.0e9, 0.0, 0.0], p_free,
                    (0.0, 2.0), 2.0, sph_unit, Boris()
                )
                @test st_hit[1] ≈ -sqrt(0.75) rtol = 1.0e-5
                @test st_hit[2] ≈ 0.5 atol = 1.0e-12
            end
            @test ForwardDiff.derivative(
                R -> trace_first_crossing(
                    SA[-5.0, 0.0, 0.0, 10.0, 0.0, 0.0], p_free, (0.0, 1.0), 1.0,
                    SphereDetector(SA[0.0, 0.0, 0.0], R), Boris()
                )[1],
                3.0
            ) ≈ -1.0
            @test ForwardDiff.derivative(
                R -> get_first_crossing(
                    solve(
                        TraceProblem(
                            SA[-5.0, 0.0, 0.0, 10.0, 0.0, 0.0], (0.0, 1.0),
                            prepare(; B = (r, t) -> SA[0.0, 0.0, 0.0], q = 1.0, m = 1.0)
                        ),
                        Boris(); dt = 1.0
                    ),
                    SphereDetector(SA[0.0, 0.0, 0.0], R)
                )[1],
                3.0
            ) ≈ -1.0

            # Single-step chord entering and exiting sphere (s1 > 0 and s2 > 0)
            st_chord = trace_first_crossing(
                SA[-5.0, 0.0, 0.0, 10.0, 0.0, 0.0], p_free, (0.0, 1.0), 1.0,
                sphere, Boris()
            )
            @test st_chord[1] ≈ -3.0 atol = 1.0e-12
            p_free_tp = prepare(; B = (r, t) -> SA[0.0, 0.0, 0.0], q = 1.0, m = 1.0)
            sol_chord = solve(
                TraceProblem(SA[-5.0, 0.0, 0.0, 10.0, 0.0, 0.0], (0.0, 1.0), p_free_tp),
                Boris(); dt = 1.0
            )
            @test get_first_crossing(sol_chord, sphere) ≈ st_chord rtol = 1.0e-12

            # Exact surface radius at crossing and finite AD at tangency
            st_sph_cross = trace_first_crossing(u0, p, tspan, dt, sphere, Boris())
            @test hypot(st_sph_cross[1], st_sph_cross[2], st_sph_cross[3]) ≈ 3.0 rtol =
                1.0e-12
            @test isfinite(
                ForwardDiff.derivative(
                    y -> trace_first_crossing(
                        SA[-5.0, y, 0.0, 10.0, 0.0, 0.0], p_free, (0.0, 1.0), 1.0,
                        sphere, Boris()
                    )[1],
                    3.0
                )
            )

            # Compare with Meshes / get_first_crossing
            sol = solve(TraceProblem(u0, tspan, p), Boris(); dt)
            @test get_first_crossing(sol, plane) ≈ st_plane rtol = 1.0e-12
            @test get_first_crossing(sol, disk) ≈
                trace_first_crossing(u0, p, tspan, dt, disk, Boris()) rtol = 1.0e-12
            @test get_first_crossing(sol, sphere) ≈
                trace_first_crossing(u0, p, tspan, dt, sphere, Boris()) rtol = 1.0e-12

            # Disk outside radius -> NaN
            disk_small = DiskDetector(SA[3.0, 5.0, 0.0], SA[1.0, 0.0, 0.0], 0.5)
            @test all(isnan, trace_first_crossing(u0, p, tspan, dt, disk_small, Boris()))
            @test all(isnan, get_first_crossing(sol, disk_small))

            # Grazing tangent SphereDetector segment ending on surface (s2 == 0, Δ < 0)
            let sd = SphereDetector(SA[0.0, 0.0, 0.0], 1.0),
                    r2 = SA[cos(0.07), sin(0.07), 0.0],
                    r1 = r2 + SA[-sin(0.07), cos(0.07), 0.0]
                s1 = TestParticle._detector_signed_distance(r1, sd)
                s2 = TestParticle._detector_signed_distance(r2, sd)
                @test iszero(s2)
                crossed, θ = TestParticle._segment_crossing_fraction(r1, r2, s1, s2, sd)
                @test crossed && θ == 1.0
            end

            # Starting directly on the detector returns initial state immediately
            let u0_on = SA[3.0, 0.0, 0.0, 1.0, 0.0, 0.0],
                    sol_on = solve(TraceProblem(u0_on, (0.0, 1.0), p_free_tp), Boris(); dt = 0.5)
                @test trace_first_crossing(u0_on, p_free, (0.0, 1.0), 0.1, plane, Boris()) ==
                    u0_on
                @test trace_first_crossing(
                    u0_on, p_free, (0.0, 1.0), 0.1, sphere, Boris()
                ) == u0_on
                @test get_first_crossing(sol_on, plane) == u0_on
                @test get_first_crossing(sol_on, sphere) == u0_on
                @test get_first_crossing(sol_on, disk) == u0_on
            end

            # Ensemble / vector get_first_crossing overload
            let eprob_c = EnsembleProblem(
                    TraceProblem(u0, tspan, p);
                    prob_func = (pr, ctx) -> remake(
                        pr; u0 = SA[0.0, 0.0, 0.0, 2.0 + 0.1 * ctx.sim_id, 0.2, 0.0]
                    )
                ),
                    esol_c = solve(eprob_c, Boris(), EnsembleSerial(); dt, trajectories = 3)
                crossings_ens = get_first_crossing(esol_c, plane)
                crossings_vec = get_first_crossing(esol_c.u, plane)
                @test length(crossings_ens) == 3
                @test all(st -> st[1] ≈ 3.0, crossings_ens)
                @test crossings_vec == crossings_ens
            end

            # Early termination via isoutside -> NaN
            st_oob = trace_first_crossing(
                u0, p, tspan, dt, plane, Boris();
                isoutside = (u, pr, t) -> u[1] > 1.0
            )
            @test all(isnan, st_oob)

            # ForwardDiff through trace_first_crossing w.r.t. u0, B0, and detector position
            f_cross_vx(vx0) = trace_first_crossing(
                SA[0.0, 0.0, 0.0, vx0, 0.2, 0.0], p, tspan, dt, plane, Boris()
            )[2]
            @test ForwardDiff.derivative(f_cross_vx, 2.0) ≈
                _fd_deriv(f_cross_vx, 2.0) rtol = 1.0e-5

            f_cross_B(B0) = begin
                pB = prepare(; B = (r, t) -> SA[0.0, 0.0, B0], q = 1.0, m = 1.0)
                return trace_first_crossing(u0, pB, tspan, dt, sphere, Boris())[4]
            end
            @test ForwardDiff.derivative(f_cross_B, 0.1) ≈
                _fd_deriv(f_cross_B, 0.1) rtol = 1.0e-5

            f_cross_det(x_det) = trace_first_crossing(
                u0, p, tspan, dt, PlaneDetector(SA[x_det, 0.0, 0.0], SA[1.0, 0.0, 0.0]),
                Boris()
            )[5]
            @test ForwardDiff.derivative(f_cross_det, 3.0) ≈
                _fd_deriv(f_cross_det, 3.0) rtol = 1.0e-5

            # vdf_backward_trace parity: PlaneDetector vs Meshes.Plane
            B_mag = 10.0e-9
            V_drift = -400.0e3
            p_vdf = prepare(;
                E = (r, t) -> SA[0.0, B_mag * V_drift, 0.0],
                B = (r, t) -> SA[0.0, 0.0, B_mag],
                species = Proton
            )
            f_src(v) = exp(-sum(abs2, v .- SA[V_drift, 0.0, 0.0]) / (100.0e3)^2)
            src_det = PlaneDetector(SA[300.0e3, 0.0, 0.0], SA[1.0, 0.0, 0.0])
            src_mesh = Meshes.Plane(
                Meshes.Point(300.0e3, 0.0, 0.0), Meshes.Vec(1.0, 0.0, 0.0)
            )
            dt_vdf = TestParticle.get_gyroperiod(B_mag) / 20
            d_det = vdf_backward_trace(
                p_vdf, -200.0e3, src_det, f_src;
                v_range = 200.0e3, dv = 100.0e3, dt = dt_vdf,
                tspan = (0.0, -4.0), adaptive = false, alg = Boris()
            )
            d_mesh = vdf_backward_trace(
                p_vdf, -200.0e3, src_mesh, f_src;
                v_range = 200.0e3, dv = 100.0e3, dt = dt_vdf,
                tspan = (0.0, -4.0), adaptive = false, alg = Boris()
            )
            @test d_det.f ≈ d_mesh.f rtol = 1.0e-12

            d_det_vec = vdf_backward_trace(
                p_vdf, SA[-200.0e3, 0.0, 0.0], src_det, f_src;
                v_range = 200.0e3, dv = 100.0e3, dt = dt_vdf,
                tspan = (0.0, -4.0), adaptive = false, alg = Boris()
            )
            @test d_det_vec.f ≈ d_det.f rtol = 1.0e-12

            # Backward pass supports nonzero F and strips :c; still rejects RelOnlyBoris
            p_vdf_forced = prepare(;
                E = p_vdf.E, B = p_vdf.B, F = r -> SA[0.0, 0.0, 1.0e-22], species = Proton
            )
            d_forced = vdf_backward_trace(
                p_vdf_forced, -200.0e3, src_det, f_src;
                v_range = 200.0e3, dv = 100.0e3, dt = dt_vdf,
                tspan = (0.0, -4.0), adaptive = false, alg = Boris()
            )
            @test any(>(0), d_forced.f)
            for rel_alg in (Vay(), AdaptiveVay(), HigueraCary(), AdaptiveHigueraCary())
                @test_throws ArgumentError vdf_backward_trace(
                    p_vdf, -200.0e3, src_det, f_src;
                    v_range = 200.0e3, dv = 100.0e3, dt = dt_vdf,
                    tspan = (0.0, -4.0), adaptive = false, alg = rel_alg
                )
            end
            p_vdf_nof = (; q2m = p_vdf.q2m, E = p_vdf.E, B = p_vdf.B)
            d_nof = vdf_backward_trace(
                p_vdf_nof, -200.0e3, src_det, f_src;
                v_range = 200.0e3, dv = 100.0e3, dt = dt_vdf,
                tspan = (0.0, -4.0), adaptive = false, alg = Boris()
            )
            @test d_nof.f ≈ d_det.f rtol = 1.0e-12

            # Stripping c keeps FullOrbit non-relativistic even with small c in param
            p_small_c = prepare(;
                E = (r, t) -> SA[0.0, B_mag * V_drift, 0.0],
                B = (r, t) -> SA[0.0, 0.0, B_mag],
                species = Proton, c = 100.0e3
            )
            d_det_c = vdf_backward_trace(
                p_small_c, -200.0e3, src_det, f_src;
                v_range = 200.0e3, dv = 100.0e3, dt = dt_vdf,
                tspan = (0.0, -4.0), adaptive = false, alg = Boris()
            )
            d_mesh_c = vdf_backward_trace(
                p_small_c, -200.0e3, src_mesh, f_src;
                v_range = 200.0e3, dv = 100.0e3, dt = dt_vdf,
                tspan = (0.0, -4.0), adaptive = false, alg = Boris()
            )
            @test d_det_c.f ≈ d_mesh_c.f rtol = 1.0e-12

            p_custom_c = _CustomRelParam(
                p_small_c.q2m, p_small_c.E, p_small_c.B, p_small_c.c
            )
            d_custom_c = vdf_backward_trace(
                p_custom_c, -200.0e3, src_det, f_src;
                v_range = 200.0e3, dv = 100.0e3, dt = dt_vdf,
                tspan = (0.0, -4.0), adaptive = false, alg = Boris()
            )
            @test d_custom_c.f ≈ d_det_c.f rtol = 1.0e-12

            # Fixed-step restriction: trace_first_crossing rejects adaptive algs;
            # vdf_backward_trace keeps AdaptiveBoris on the adaptive solve path.
            @test_throws ArgumentError trace_first_crossing(
                SA[0.0, 0.0, 0.0, 1.0e5, 0.0, 0.0], p_vdf, (0.0, -4.0), dt_vdf,
                src_det, AdaptiveBoris(safety = 0.05)
            )
            d_adap_det = vdf_backward_trace(
                p_vdf, -200.0e3, src_det, f_src;
                v_range = 200.0e3, dv = 100.0e3, dt = dt_vdf,
                tspan = (0.0, -4.0), adaptive = false,
                alg = AdaptiveBoris(safety = 0.05)
            )
            d_adap_mesh = vdf_backward_trace(
                p_vdf, -200.0e3, src_mesh, f_src;
                v_range = 200.0e3, dv = 100.0e3, dt = dt_vdf,
                tspan = (0.0, -4.0), adaptive = false,
                alg = AdaptiveBoris(safety = 0.05)
            )
            @test d_adap_det.f ≈ d_adap_mesh.f rtol = 1.0e-12
        end
    end
end

end # module test_ad
