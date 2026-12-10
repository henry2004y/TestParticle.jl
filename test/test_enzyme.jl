module test_enzyme

using Test
using BorisPushers
using StaticArrays
using Enzyme
using Checkpointing

const _FD_H = 1.0e-6

function _fd_grad(f, x::SVector{3, Float64}; h::Float64 = _FD_H)
    return SVector{3, Float64}(
        ntuple(3) do i
            dx = SVector{3, Float64}(ntuple(j -> j == i ? h : 0.0, 3))
            (f(x + dx) - f(x - dx)) / (2 * h)
        end
    )
end

@testset "Enzyme reverse-mode AD through Boris pushers" begin
    let E_const(r, t) = SA[0.1 * r[1], 0.5, -0.1],
            r0 = SA[0.1, -0.2, 0.3],
            v0 = SA[0.6, 0.2, -0.1],
            dt = 0.05,
            t0 = 0.0,
            nt = 30

        for alg in (
                Boris(),
                MultistepBoris2(; n = 2),
                MultistepBoris4(; n = 2),
                Vay(),
                HigueraCary(),
            )
            loss(r_in, v_in, Bz, q2m) = begin
                Bf(r, t) = SA[0.0, 0.0, Bz * (1.0 + 0.05 * r[1])]
                p = (; q2m, E = E_const, B = Bf, c = 2.0)
                r_end, v_end = trace_boris(r_in, v_in, p, dt, t0, nt, alg)
                return sum(abs2, r_end) + 0.25 * sum(abs2, v_end)
            end

            dr, dv, dBz, dq2m = Enzyme.autodiff(
                Reverse, loss, Active, Active(r0), Active(v0), Active(1.0), Active(1.0)
            )[1]

            @test dr ≈ _fd_grad(r -> loss(r, v0, 1.0, 1.0), r0) rtol = 1.0e-5
            @test dv ≈ _fd_grad(v -> loss(r0, v, 1.0, 1.0), v0) rtol = 1.0e-5
            @test dBz ≈ (loss(r0, v0, 1.0 + _FD_H, 1.0) - loss(r0, v0, 1.0 - _FD_H, 1.0)) /
                (2 * _FD_H) rtol = 1.0e-5
            @test dq2m ≈ (loss(r0, v0, 1.0, 1.0 + _FD_H) - loss(r0, v0, 1.0, 1.0 - _FD_H)) /
                (2 * _FD_H) rtol = 1.0e-5
        end

        # Zero-field B = 0 reverse-mode AD (no NaN)
        for alg in (Vay(), HigueraCary(), MultistepBoris4(; n = 2))
            loss_zero(r_in, v_in, Bz) = begin
                Bf(r, t) = SA[0.0, 0.0, Bz]
                p = (; q2m = 1.0, E = E_const, B = Bf, c = 2.0)
                r_end, _ = trace_boris(r_in, v_in, p, dt, t0, nt, alg)
                return sum(abs2, r_end)
            end
            dr, dv, dBz = Enzyme.autodiff(
                Reverse, loss_zero, Active, Active(r0), Active(v0), Active(0.0)
            )[1]
            @test all(isfinite, dr) && all(isfinite, dv) && isfinite(dBz)
            @test dBz ≈ (loss_zero(r0, v0, _FD_H) - loss_zero(r0, v0, -_FD_H)) /
                (2 * _FD_H) rtol = 1.0e-5
        end
    end

    @testset "Checkpointed reverse-mode AD with Checkpointing.Revolve" begin
        let E_const(r, t) = SA[0.0, 0.5, 0.0],
                r0 = SA[0.0, 0.0, 0.0],
                v0 = SA[0.8, 0.2, 0.0],
                dt = 0.05,
                t0 = 0.0,
                nt = 50

            loss_plain(r_in, v_in, Bz) = begin
                Bf(r, t) = SA[0.0, 0.0, Bz]
                p = (; q2m = 1.0, E = E_const, B = Bf, c = 2.0)
                r_end, v_end = trace_boris(r_in, v_in, p, dt, t0, nt, Boris())
                return sum(abs2, r_end) + 0.1 * sum(abs2, v_end)
            end

            loss_chk(r_in, v_in, Bz) = begin
                Bf(r, t) = SA[0.0, 0.0, Bz]
                p = (; q2m = 1.0, E = E_const, B = Bf, c = 2.0)
                r_end, v_end = BorisPushers.trace_boris_checkpointed(
                    r_in, v_in, p, dt, t0, nt, Boris()
                )
                return sum(abs2, r_end) + 0.1 * sum(abs2, v_end)
            end

            g_plain = Enzyme.autodiff(
                Reverse, loss_plain, Active, Active(r0), Active(v0), Active(1.0)
            )[1]
            g_chk = Enzyme.autodiff(
                Reverse, loss_chk, Active, Active(r0), Active(v0), Active(1.0)
            )[1]
            @test g_chk[1] ≈ g_plain[1] rtol = 1.0e-12
            @test g_chk[2] ≈ g_plain[2] rtol = 1.0e-12
            @test g_chk[3] ≈ g_plain[3] rtol = 1.0e-12

            # Edge cases: nt = 0, nt = 1, nt < checkpoints, Int t0, negative dt,
            # time-dependent fields
            E_td(r, t) = SA[0.1 * r[1] + 0.05 * sin(t), 0.5, -0.1]
            for (nsteps, t0_use, dt_use, scheme, alg_c) in (
                    (0, 0.0, dt, Revolve(1), Boris()),
                    (1, 0.0, dt, Revolve(1), Boris()),
                    (3, 0.0, dt, Revolve(10), Boris()),
                    (10, 0, dt, Revolve(3), Boris()),
                    (10, 0.0, -dt, Revolve(3), Boris()),
                    (20, 0.0, dt, Revolve(5), Vay()),
                    (20, 0.0, dt, Revolve(5), HigueraCary()),
                    (20, 0.0, dt, Revolve(5), MultistepBoris4(; n = 2)),
                )
                l_plain(r_in, v_in, Bz) = begin
                    Bf(r, t) = SA[0.0, 0.0, Bz * (1.0 + 0.05 * r[1] + 0.1 * cos(t))]
                    p = (; q2m = 1.0, E = E_td, B = Bf, c = 2.0)
                    r_end, v_end = trace_boris(r_in, v_in, p, dt_use, t0_use, nsteps, alg_c)
                    return sum(abs2, r_end) + 0.1 * sum(abs2, v_end)
                end
                l_chk(r_in, v_in, Bz) = begin
                    Bf(r, t) = SA[0.0, 0.0, Bz * (1.0 + 0.05 * r[1] + 0.1 * cos(t))]
                    p = (; q2m = 1.0, E = E_td, B = Bf, c = 2.0)
                    r_end, v_end = BorisPushers.trace_boris_checkpointed(
                        r_in, v_in, p, dt_use, t0_use, nsteps, alg_c; scheme
                    )
                    return sum(abs2, r_end) + 0.1 * sum(abs2, v_end)
                end
                gp = Enzyme.autodiff(
                    Reverse, l_plain, Active, Active(r0), Active(v0), Active(1.0)
                )[1]
                gc = Enzyme.autodiff(
                    Reverse, l_chk, Active, Active(r0), Active(v0), Active(1.0)
                )[1]
                @test gc[1] ≈ gp[1] rtol = 1.0e-12
                @test gc[2] ≈ gp[2] rtol = 1.0e-12
                @test gc[3] ≈ gp[3] rtol = 1.0e-12
            end
        end
    end

    @testset "Batch trace_boris! Enzyme reverse mode" begin
        let E_const(r, t) = SA[0.0, 0.2, 0.0],
                B_const(r, t) = SA[0.0, 0.0, 1.0],
                p = (; q2m = 1.0, E = E_const, B = B_const),
                xv_in = [0.0 0.0 0.0 1.0 0.0 0.0; 0.1 0.2 0.0 0.5 -0.3 0.2],
                dxv_in = zeros(size(xv_in)),
                xv_out = zeros(size(xv_in))

            batch_loss!(out, inp) = begin
                trace_boris!(out, inp, p, 0.05, 0.0, 20, Boris())
                return sum(abs2, out[:, 1:3])
            end
            dxv_out = zero(xv_out)
            Enzyme.autodiff(
                Reverse, batch_loss!, Active,
                Duplicated(xv_out, dxv_out), Duplicated(xv_in, dxv_in)
            )
            for i in 1:2, j in 1:6
                inp_p = copy(xv_in); inp_p[i, j] += _FD_H
                inp_m = copy(xv_in); inp_m[i, j] -= _FD_H
                fd = (
                    batch_loss!(similar(xv_out), inp_p) -
                        batch_loss!(similar(xv_out), inp_m)
                ) / (2 * _FD_H)
                @test dxv_in[i, j] ≈ fd rtol = 1.0e-5
            end
        end
    end
end

end # module test_enzyme
