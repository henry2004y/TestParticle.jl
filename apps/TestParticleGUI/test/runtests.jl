using Aqua
using Strata
using TOML
using Test
using TestParticleGUI

function _check_eval_alloc(fm::FieldModel, r::Vec3, t::Float64)
    @inferred eval_eb!(fm, r, t)
    eval_eb!(fm, r, t)
    return @allocated eval_eb!(fm, r, t)
end

function _bench_steady_frame!(
        list::DrawList, app::AppState, ui::UIContext, metrics::AppMetrics,
    )::Int
    for _ in 1:5
        TestParticleGUI.render_app!(list, app, ui, 1280.0f0, 800.0f0, metrics)
    end
    return @allocated TestParticleGUI.render_app!(
        list, app, ui, 1280.0f0, 800.0f0, metrics,
    )
end

function _bench_simulation(scenario::Int32)::Tuple{Int, Int, Float64}
    app = AppState(; scenario = scenario)
    run_simulation!(app.data, app.params, app.bc)
    allocs = @allocated run_simulation!(app.data, app.params, app.bc)
    t0 = time_ns()
    run_simulation!(app.data, app.params, app.bc)
    elapsed_s = (time_ns() - t0) / 1.0e9
    return length(app.data.ts), allocs, elapsed_s
end

@testset "TestParticleGUI" begin
    @testset "Headless run and screenshot" begin
        @test run_gui(; args = ["--cpu", "--headless", "--frames=3"]) == Cint(0)

        default_dir = TestParticleGUI._default_user_dir()
        @test default_dir isa String
        @test !isempty(default_dir)
        @test isdir(default_dir)
        @test TestParticleGUI._is_dir_writable(default_dir)

        mktempdir() do tmp
            w_dir = joinpath(tmp, "work")
            h_dir = joinpath(tmp, "home")
            ro_dir = joinpath(tmp, "readonly")
            mkpath(w_dir)
            mkpath(h_dir)
            mkpath(ro_dir)

            @test TestParticleGUI._default_user_dir(w_dir, h_dir) == w_dir
            @test TestParticleGUI._default_user_dir("/", h_dir) == h_dir
            @test TestParticleGUI._default_user_dir(joinpath(tmp, "missing"), h_dir) == h_dir

            try
                if Sys.iswindows()
                    run(pipeline(`icacls $ro_dir /deny "*S-1-1-0:(WD,AD)"`; stdout = devnull, stderr = devnull))
                    @test isdir(ro_dir)
                    @test !TestParticleGUI._is_dir_writable(ro_dir)
                    @test TestParticleGUI._default_user_dir(ro_dir, h_dir) == h_dir
                else
                    chmod(ro_dir, 0o555)
                    if ccall(:geteuid, Cuint, ()) != Cuint(0)
                        @test !TestParticleGUI._is_dir_writable(ro_dir)
                        @test TestParticleGUI._default_user_dir(ro_dir, h_dir) == h_dir
                    end
                end
            finally
                if Sys.iswindows()
                    run(pipeline(`icacls $ro_dir /remove:d "*S-1-1-0"`; stdout = devnull, stderr = devnull))
                else
                    chmod(ro_dir, 0o755)
                end
            end

            png_path = joinpath(tmp, "dipole.png")
            @test render_screenshot(png_path; scenario = Int32(1))
            @test isfile(png_path)
            @test filesize(png_path) > 1000
            hdr = open(io -> read(io, 4), png_path)
            @test hdr == UInt8[0x89, 0x50, 0x4e, 0x47]

            sol_png = joinpath(tmp, "solver_tab.png")
            @test render_screenshot(
                sol_png; scenario = Int32(1), sidebar_tab = Int32(2),
            )
            @test isfile(sol_png) && filesize(sol_png) > 1000

            sample_vtk = joinpath(tmp, "sample.vtk")
            write_sample_field(sample_vtk)
            em_png = joinpath(tmp, "em_load_tab.png")
            @test render_screenshot(
                em_png;
                setup_mode = Int32(2),
                sidebar_tab = Int32(3),
                field_source = Int32(3),
                file_path = sample_vtk,
            )
            @test isfile(em_png) && filesize(em_png) > 1000
        end
    end

    @testset "Bytecode VM" begin
        code = """
        L = 2.0
        Bx = -x * z / L^2
        By = sin(y)
        Bz = 1.0 + (z / L)^2
        Ex = 0.5 * t
        """
        ok, err, prog = compile_expr_program(code)
        @test ok
        @test isempty(err)
        @test prog.has_e
        @test prog.is_time_dep

        fm = compile_analytical_fields(code)
        @test isempty(fm.error_msg)
        r = Vec3(1.0, 0.5, 2.0)
        e_vec, b_vec = eval_eb!(fm, r, 4.0)
        @test e_vec.x ≈ 2.0
        @test e_vec.y ≈ 0.0
        @test e_vec.z ≈ 0.0
        @test b_vec.x ≈ -0.5
        @test b_vec.y ≈ sin(0.5)
        @test b_vec.z ≈ 2.0

        for tmpl in TestParticleGUI.ANALYTICAL_TEMPLATES
            tfm = compile_analytical_fields(tmpl)
            @test isempty(tfm.error_msg)
        end

        for bad in ("", "Ex = 1.0", "x = 1.0")
            ok_bad, err_bad, _ = compile_expr_program(bad)
            @test !ok_bad
            @test !isempty(err_bad)
        end
    end

    @testset "VTK read/write roundtrip" begin
        mktempdir() do tmp
            xs = collect(range(-2.0, 2.0; length = 5))
            ys = collect(range(-1.5, 1.5; length = 4))
            zs = collect(range(-1.0, 1.0; length = 3))
            nx, ny, nz = length(xs), length(ys), length(zs)
            npts = nx * ny * nz

            bx = Vector{Float64}(undef, npts)
            by = Vector{Float64}(undef, npts)
            bz = Vector{Float64}(undef, npts)
            ex = Vector{Float64}(undef, npts)
            ey = Vector{Float64}(undef, npts)
            ez = Vector{Float64}(undef, npts)

            idx = 0
            for k in 1:nz, j in 1:ny, i in 1:nx
                idx += 1
                xi, yj, zk = xs[i], ys[j], zs[k]
                bx[idx] = 2.0 * xi + 0.5
                by[idx] = -3.0 * yj
                bz[idx] = 4.0 * zk + 1.0
                ex[idx] = 0.25 * xi
                ey[idx] = -0.5 * yj
                ez[idx] = 0.75 * zk
            end

            vtk_path = joinpath(tmp, "linear_grid.vtk")
            @test write_vtk(
                vtk_path, xs, ys, zs, bx, by, bz; ex = ex, ey = ey, ez = ez,
            ) == vtk_path

            p = Vec3(0.35, -0.25, 0.4)
            for order in (1, 3)
                fm = load_field_file(vtk_path; order = order)
                @test isempty(fm.error_msg)
                @test fm.has_grid_bounds
                e_vec, b_vec = eval_eb!(fm, p, 0.0)
                @test b_vec.x ≈ 2.0 * p.x + 0.5
                @test b_vec.y ≈ -3.0 * p.y
                @test b_vec.z ≈ 4.0 * p.z + 1.0
                @test e_vec.x ≈ 0.25 * p.x
                @test e_vec.y ≈ -0.5 * p.y
                @test e_vec.z ≈ 0.75 * p.z

                e_out, b_out = eval_eb!(fm, Vec3(10.0, 0.0, 0.0), 0.0)
                @test isnan(e_out.x)
                @test isnan(b_out.x)
            end

            sample_path = joinpath(tmp, "sample.vtk")
            @test write_sample_field(sample_path) == sample_path
            sfm = load_field_file(sample_path; order = 1)
            @test isempty(sfm.error_msg)
            _, sb = eval_eb!(sfm, Vec3(1.0, -1.0, 2.0), 0.0)
            @test sb.x ≈ -1.0e-8 * 1.0 * 2.0 / 4.0
            @test sb.y ≈ -1.0e-8 * (-1.0) * 2.0 / 4.0
            @test sb.z ≈ 1.0e-8 * (1.0 + (2.0 / 2.0)^2)

            vti_path = joinpath(tmp, "uniform.vti")
            open(vti_path, "w") do io
                println(io, "<?xml version=\"1.0\"?>")
                println(
                    io,
                    "<VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">",
                )
                println(
                    io,
                    "  <ImageData WholeExtent=\"0 1 0 1 0 1\" Origin=\"-1 -1 -1\" Spacing=\"2 2 2\">",
                )
                println(io, "    <Piece Extent=\"0 1 0 1 0 1\">")
                println(io, "      <PointData>")
                println(
                    io,
                    "        <DataArray type=\"Float64\" Name=\"B\" NumberOfComponents=\"3\" format=\"ascii\">",
                )
                for _ in 1:8
                    println(io, "          0.0 0.0 1.5")
                end
                println(io, "        </DataArray>")
                println(
                    io,
                    "        <DataArray type=\"Float64\" Name=\"E\" NumberOfComponents=\"3\" format=\"ascii\">",
                )
                for _ in 1:8
                    println(io, "          0.25 -0.5 0.0")
                end
                println(io, "        </DataArray>")
                println(io, "      </PointData>")
                println(io, "    </Piece>")
                println(io, "  </ImageData>")
                println(io, "</VTKFile>")
            end
            vfm = load_field_file(vti_path; order = 1)
            @test isempty(vfm.error_msg)
            @test vfm.grid.is_uniform
            @test vfm.grid.b_min ≈ 1.5
            @test vfm.grid.b_max ≈ 1.5
            @test vfm.grid.e_min ≈ hypot(0.25, -0.5)
            @test vfm.grid.e_max ≈ hypot(0.25, -0.5)
            glines = format_grid_inspector_lines(vfm)
            @test any(s -> occursin("Uniform", s), glines)
            @test any(s -> occursin("Fields: B + E", s), glines)
            ve, vb = eval_eb!(vfm, Vec3(0.0, 0.0, 0.0), 0.0)
            @test ve.x ≈ 0.25
            @test ve.y ≈ -0.5
            @test ve.z ≈ 0.0
            @test vb.x ≈ 0.0
            @test vb.y ≈ 0.0
            @test vb.z ≈ 1.5
        end
    end

    @testset "Solver settings, adaptive Boris, and stopping criteria" begin
        params = SimParams(; scenario = Int32(1))
        params.p4 = 2.0
        bc = BoundaryConfig()

        sc_ad = SolverConfig()
        sc_ad.step_mode = Int32(TestParticleGUI.STEP_ADAPTIVE)
        sc_ad.steps_per_gyro = Int32(25)
        sc_ad.dt_min = 1.0e-8
        sc_ad.dt_max = 0.05
        d_ad = TrajectoryData()
        run_simulation!(d_ad, params, bc; solver_cfg = sc_ad)
        @test isempty(d_ad.error_msg)
        @test d_ad.was_adaptive
        @test d_ad.dt_min_used < d_ad.dt_max_used
        @test d_ad.steps_taken > Int64(100)
        @test d_ad.rel_energy_err < 1.0e-3
        @test d_ad.exit_fate == TestParticleGUI.FATE_ACTIVE

        # Grad-B adaptive test in Custom mode
        fm_grad = compile_analytical_fields("Bz = 1.0e-8 * (1.0 + 0.5 * y)")
        @test isempty(fm_grad.error_msg)
        c_grad = CustomConfig()
        c_grad.x0 = 0.0; c_grad.y0 = 0.0; c_grad.z0 = 0.0
        c_grad.vx0 = 0.0; c_grad.vy0 = 1.5; c_grad.vz0 = 0.0
        c_grad.t_end = 25.0
        sc_grad = SolverConfig()
        sc_grad.step_mode = Int32(TestParticleGUI.STEP_ADAPTIVE)
        sc_grad.steps_per_gyro = Int32(30)
        d_grad = TrajectoryData()
        run_custom_simulation!(d_grad, params, c_grad, bc, fm_grad; solver_cfg = sc_grad)
        @test isempty(d_grad.error_msg)
        @test d_grad.was_adaptive
        @test d_grad.dt_min_used < d_grad.dt_max_used
        @test d_grad.rel_energy_err < 1.0e-4

        # Manual fixed dt (exact and non-divisible terminal step)
        sc_man = SolverConfig()
        sc_man.step_mode = Int32(TestParticleGUI.STEP_FIXED)
        sc_man.fixed_dt_mode = Int32(TestParticleGUI.DT_MANUAL)
        sc_man.manual_dt = 0.05
        d_man = TrajectoryData()
        run_custom_simulation!(d_man, params, c_grad, bc, fm_grad; solver_cfg = sc_man)
        @test isempty(d_man.error_msg)
        @test !d_man.was_adaptive
        @test d_man.dt_used ≈ 0.05
        @test d_man.steps_taken == Int64(500)

        c_nd = CustomConfig()
        c_nd.x0 = 0.0; c_nd.y0 = 0.0; c_nd.z0 = 0.0
        c_nd.vx0 = 0.0; c_nd.vy0 = 1.5; c_nd.vz0 = 0.0
        c_nd.t_end = 1.0
        sc_nd = SolverConfig()
        sc_nd.step_mode = Int32(TestParticleGUI.STEP_FIXED)
        sc_nd.fixed_dt_mode = Int32(TestParticleGUI.DT_MANUAL)
        sc_nd.manual_dt = 0.3
        d_nd = TrajectoryData()
        run_custom_simulation!(d_nd, params, c_nd, bc, fm_grad; solver_cfg = sc_nd)
        @test isempty(d_nd.error_msg)
        @test d_nd.steps_taken == Int64(4)
        @test d_nd.dt_used ≈ 0.3
        @test d_nd.dt_min_used ≈ 0.1
        @test d_nd.dt_max_used ≈ 0.3
        @test d_nd.t_simulated ≈ 1.0
        @test d_nd.ts[2] - d_nd.ts[1] ≈ 0.3
        @test d_nd.ts[end] - d_nd.ts[end - 1] ≈ 0.1

        c_div = CustomConfig()
        c_div.x0 = 0.0; c_div.y0 = 0.0; c_div.z0 = 0.0
        c_div.vx0 = 0.0; c_div.vy0 = 1.5; c_div.vz0 = 0.0
        c_div.t_end = 0.3
        sc_div = SolverConfig()
        sc_div.step_mode = Int32(TestParticleGUI.STEP_FIXED)
        sc_div.fixed_dt_mode = Int32(TestParticleGUI.DT_MANUAL)
        sc_div.manual_dt = 0.1
        d_div = TrajectoryData()
        run_custom_simulation!(d_div, params, c_div, bc, fm_grad; solver_cfg = sc_div)
        @test d_div.steps_taken == Int64(3)
        @test d_div.dt_min_used ≈ 0.1

        # Relativistic adaptive timestep invariance to non-firing energy cutoff
        fm_rel = compile_analytical_fields("Bz = 1.0e-8\nEz = 1.0e-3")
        c_rel = CustomConfig()
        c_rel.relativistic = true
        c_rel.ic_mode = Int32(TestParticleGUI.IC_PITCH_ENERGY)
        c_rel.ek_ev = 1.0e6
        c_rel.pitch_deg = 45.0
        c_rel.t_end = 2.0
        sc_r1 = SolverConfig()
        sc_r1.step_mode = Int32(TestParticleGUI.STEP_ADAPTIVE)
        sc_r1.steps_per_gyro = Int32(12)
        sc_r1.max_steps = Int64(5000)
        sc_r2 = TestParticleGUI.copy_solver_config(sc_r1)
        sc_r2.stop_ek_max = true
        sc_r2.ek_max_ev = 1.0e12
        d_r1 = TrajectoryData()
        d_r2 = TrajectoryData()
        run_custom_simulation!(d_r1, params, c_rel, bc, fm_rel; solver_cfg = sc_r1)
        run_custom_simulation!(d_r2, params, c_rel, bc, fm_rel; solver_cfg = sc_r2)
        @test d_r1.steps_taken == d_r2.steps_taken
        @test d_r1.dt_min_used == d_r2.dt_min_used
        @test d_r1.dt_max_used == d_r2.dt_max_used
        @test d_r1.energy[end] == d_r2.energy[end]

        # Max steps stopping criterion
        sc_cap = SolverConfig()
        sc_cap.step_mode = Int32(TestParticleGUI.STEP_FIXED)
        sc_cap.fixed_dt_mode = Int32(TestParticleGUI.DT_MANUAL)
        sc_cap.manual_dt = 0.05
        sc_cap.max_steps = Int64(120)
        d_cap = TrajectoryData()
        run_custom_simulation!(d_cap, params, c_grad, bc, fm_grad; solver_cfg = sc_cap)
        @test d_cap.exit_fate == TestParticleGUI.FATE_MAX_STEPS
        @test d_cap.steps_taken == Int64(120)
        @test d_cap.time_capped

        # Energy upper bound stopping criterion
        fm_acc = compile_analytical_fields("Bz = 1.0e-8\nEz = 2.0e-4")
        c_e = CustomConfig()
        c_e.ic_mode = Int32(TestParticleGUI.IC_PITCH_ENERGY)
        c_e.ek_ev = 10.0
        c_e.pitch_deg = 0.0
        c_e.t_end = 5.0
        sc_eh = SolverConfig()
        sc_eh.step_mode = Int32(TestParticleGUI.STEP_ADAPTIVE)
        sc_eh.stop_ek_max = true
        sc_eh.ek_max_ev = 50.0
        d_eh = TrajectoryData()
        run_custom_simulation!(d_eh, params, c_e, bc, fm_acc; solver_cfg = sc_eh)
        @test isempty(d_eh.error_msg)
        @test d_eh.exit_fate == TestParticleGUI.FATE_ENERGY_HIGH
        @test d_eh.energy[end] >= 50.0

        # Energy lower bound stopping criterion
        fm_dec = compile_analytical_fields("Bz = 1.0e-8\nEz = -2.0e-4")
        c_dec = CustomConfig()
        c_dec.ic_mode = Int32(TestParticleGUI.IC_CARTESIAN)
        c_dec.vx0 = 0.0; c_dec.vy0 = 0.0; c_dec.vz0 = 5.0e4
        c_dec.t_end = 5.0
        sc_el = SolverConfig()
        sc_el.step_mode = Int32(TestParticleGUI.STEP_FIXED)
        sc_el.fixed_dt_mode = Int32(TestParticleGUI.DT_MANUAL)
        sc_el.manual_dt = 1.0e-3
        sc_el.stop_ek_min = true
        sc_el.ek_min_ev = 5.0
        d_el = TrajectoryData()
        run_custom_simulation!(d_el, params, c_dec, bc, fm_dec; solver_cfg = sc_el)
        @test isempty(d_el.error_msg)
        @test d_el.exit_fate == TestParticleGUI.FATE_ENERGY_LOW
        @test d_el.energy[end] <= 5.0

        # Relativistic Vay and HigueraCary pushers (presets + exact ExB drift)
        for sv in (
                Int32(TestParticleGUI.SOLVER_VAY),
                Int32(TestParticleGUI.SOLVER_HIGUERA_CARY),
            )
            p_dip = SimParams(; scenario = Int32(TestParticleGUI.SCENARIO_DIPOLE))
            p_dip.solver = sv
            p_dip.p4 = 2.0
            d_fix = TrajectoryData()
            run_simulation!(d_fix, p_dip, bc)
            @test isempty(d_fix.error_msg)
            @test d_fix.rel_energy_err < 1.0e-3
            @test d_fix.exit_fate == TestParticleGUI.FATE_ACTIVE

            d_vad = TrajectoryData()
            run_simulation!(d_vad, p_dip, bc; solver_cfg = sc_ad)
            @test isempty(d_vad.error_msg)
            @test d_vad.was_adaptive
            @test d_vad.rel_energy_err < 1.0e-3
            @test d_vad.exit_fate == TestParticleGUI.FATE_ACTIVE

            for sc_id in (
                    Int32(TestParticleGUI.SCENARIO_EXB),
                    Int32(TestParticleGUI.SCENARIO_CURVATURE),
                )
                p_sc = SimParams(; scenario = sc_id)
                p_sc.solver = sv
                p_sc.p4 = 10.0
                d_sc = TrajectoryData()
                run_simulation!(d_sc, p_sc, bc)
                @test isempty(d_sc.error_msg)
                @test d_sc.rel_energy_err < 1.0e-4
                @test d_sc.exit_fate == TestParticleGUI.FATE_ACTIVE
            end

            # Exact relativistic ExB drift preservation (v_d = 0.8 c along +x)
            c0 = TestParticleGUI.C_SI
            b0 = 1.0e-2
            v_exb = 0.8 * c0
            ey = v_exb * b0
            fm_exb = compile_analytical_fields("Bz = $(b0)\nEy = $(ey)")
            @test isempty(fm_exb.error_msg)
            p_exb = SimParams(; scenario = Int32(TestParticleGUI.SCENARIO_EXB))
            p_exb.solver = sv
            c_on = CustomConfig()
            c_on.relativistic = true
            c_on.species_idx = Int32(2)
            c_on.x0 = 0.0; c_on.y0 = 0.0; c_on.z0 = 0.0
            c_on.vx0 = v_exb; c_on.vy0 = 0.0; c_on.vz0 = 0.0
            c_on.t_end = 1.0e-8
            c_off = TestParticleGUI.copy_custom_config(c_on)
            c_off.relativistic = false
            sc_exb = SolverConfig()
            sc_exb.step_mode = Int32(TestParticleGUI.STEP_FIXED)
            sc_exb.fixed_dt_mode = Int32(TestParticleGUI.DT_AUTO_GYRO)
            sc_exb.steps_per_gyro = Int32(8)
            d_on = TrajectoryData()
            d_off = TrajectoryData()
            run_custom_simulation!(d_on, p_exb, c_on, bc, fm_exb; solver_cfg = sc_exb)
            run_custom_simulation!(d_off, p_exb, c_off, bc, fm_exb; solver_cfg = sc_exb)
            @test isempty(d_on.error_msg)
            @test isempty(d_off.error_msg)
            @test d_on.vxs[end] ≈ v_exb atol = 1.0e-3 * c0
            @test abs(d_on.vys[end]) < 1.0e-3 * c0
            @test abs(d_on.vzs[end]) < 1.0e-3 * c0
            @test d_off.xs == d_on.xs
            @test d_off.vxs == d_on.vxs
            @test d_off.energy == d_on.energy
        end
    end

    @testset "BorisPushersCore delegation" begin
        function _check_vel_alloc(
                v::Vec3, r::Vec3, dt::Float64, q2m::Float64, fm::FieldModel,
                solver::Int32, rel::Bool, inv_c2::Float64,
            )::Int
            TestParticleGUI._update_vel(v, r, dt, 0.0, q2m, fm, solver, rel, inv_c2)
            return @allocated TestParticleGUI._update_vel(
                v, r, dt, 0.0, q2m, fm, solver, rel, inv_c2,
            )
        end

        let fm = compile_analytical_fields("Bz = 1.0e-8\nEx = 2.0e-9"),
                r = Vec3(0.5, -0.2, 0.1),
                v = Vec3(1.2e5, -3.4e4, 5.6e4),
                q2m = TestParticleGUI.Q_PROTON / TestParticleGUI.M_PROTON,
                dt = 0.05,
                inv_c2 = inv(TestParticleGUI.C_SI^2)
            e_val, b_val = eval_eb!(fm, r, 0.0)
            vt = TestParticleGUI._to_tup3(v)
            et = TestParticleGUI._to_tup3(e_val)
            bt = TestParticleGUI._to_tup3(b_val)
            qdt2m = 0.5 * q2m * dt

            for (solver, rel, ref) in (
                    (
                        Int32(TestParticleGUI.SOLVER_BORIS), false,
                        TestParticleGUI.update_velocity_boris(vt, et, bt, qdt2m),
                    ),
                    (
                        Int32(TestParticleGUI.SOLVER_BORIS), true,
                        TestParticleGUI.update_velocity_boris(vt, et, bt, qdt2m, inv_c2),
                    ),
                    (
                        Int32(TestParticleGUI.SOLVER_MB4), false,
                        TestParticleGUI.update_velocity_multistep(
                            vt, et, bt, qdt2m, 2, Val(4),
                        ),
                    ),
                    (
                        Int32(TestParticleGUI.SOLVER_MB4), true,
                        TestParticleGUI.update_velocity_multistep(
                            vt, et, bt, qdt2m, inv_c2, 2, Val(4),
                        ),
                    ),
                    (
                        Int32(TestParticleGUI.SOLVER_MB6), false,
                        TestParticleGUI.update_velocity_multistep(
                            vt, et, bt, qdt2m, 4, Val(6),
                        ),
                    ),
                    (
                        Int32(TestParticleGUI.SOLVER_MB6), true,
                        TestParticleGUI.update_velocity_multistep(
                            vt, et, bt, qdt2m, inv_c2, 4, Val(6),
                        ),
                    ),
                    (
                        Int32(TestParticleGUI.SOLVER_VAY), false,
                        TestParticleGUI.update_velocity_vay(vt, et, bt, qdt2m, inv_c2),
                    ),
                    (
                        Int32(TestParticleGUI.SOLVER_VAY), true,
                        TestParticleGUI.update_velocity_vay(vt, et, bt, qdt2m, inv_c2),
                    ),
                    (
                        Int32(TestParticleGUI.SOLVER_HIGUERA_CARY), false,
                        TestParticleGUI.update_velocity_higuera_cary(
                            vt, et, bt, qdt2m, inv_c2,
                        ),
                    ),
                    (
                        Int32(TestParticleGUI.SOLVER_HIGUERA_CARY), true,
                        TestParticleGUI.update_velocity_higuera_cary(
                            vt, et, bt, qdt2m, inv_c2,
                        ),
                    ),
                )
                got = TestParticleGUI._update_vel(
                    v, r, dt, 0.0, q2m, fm, solver, rel, inv_c2,
                )
                @test got === Vec3(ref[1], ref[2], ref[3])
                @test _check_vel_alloc(v, r, dt, q2m, fm, solver, rel, inv_c2) == 0
            end
        end
    end

    @testset "Multi-particle ensemble and batch generator" begin
        base = ParticleSpec()
        batch_p = generate_particle_batch(
            base, Int32(TestParticleGUI.BATCH_PITCH), 4, 20.0, 80.0,
        )
        @test length(batch_p) == 4
        @test batch_p[1].pitch_deg ≈ 20.0
        @test batch_p[end].pitch_deg ≈ 80.0
        @test all(p -> p.ic_mode == Int32(TestParticleGUI.IC_PITCH_ENERGY), batch_p)

        batch_e = generate_particle_batch(
            base, Int32(TestParticleGUI.BATCH_ENERGY), 3, 1.0e2, 1.0e4; log_scale = true,
        )
        @test length(batch_e) == 3
        @test batch_e[2].ek_ev ≈ 1.0e3

        # Heterogeneous Proton + Electron + disabled Positron
        p1 = ParticleSpec()
        p1.species_idx = Int32(1)
        p1.z0 = -0.5
        p2 = ParticleSpec()
        p2.species_idx = Int32(2)
        p2.z0 = 0.5
        p3 = ParticleSpec()
        p3.species_idx = Int32(3)
        p3.enabled = false

        fm = compile_analytical_fields("Bz = 1.0e-8")
        params = SimParams(; scenario = Int32(2))
        custom = CustomConfig()
        custom.t_end = 5.0
        bc = BoundaryConfig()
        sc = SolverConfig()
        sc.max_steps = Int64(2000)

        trajs = TrajectoryData[]
        tidxs = Int32[]
        umin, umax, err = run_custom_ensemble!(
            trajs, tidxs, params, custom, ParticleSpec[p1, p2, p3], bc, fm;
            solver_cfg = sc,
        )
        @test isempty(err)
        @test length(trajs) == 2
        @test tidxs == Int32[1, 2]
        @test trajs[1].energy_unit == trajs[2].energy_unit
        @test trajs[1].t_gyro != trajs[2].t_gyro
        @test umin.z <= -0.5 && umax.z >= 0.5

        # Steady-frame rendering with multi-particle ensemble
        atlas = TestParticleGUI._load_gui_atlas()
        ui = UIContext(atlas, InputState())
        list = DrawList(65536)
        app = AppState(; scenario = Int32(2), setup_mode = Int32(2))
        app.particles = ParticleSpec[p1, p2]
        TestParticleGUI._rebuild_particle_ui_cache!(app)
        TestParticleGUI.refresh_simulation!(app)
        metrics = AppMetrics()
        metrics.fps = 60.0f0
        @test _bench_steady_frame!(list, app, ui, metrics) <= 256

        # Atomic ensemble commit on failure preserves previous trajectories & bounds
        prev_ts1 = copy(trajs[1].ts)
        prev_len = length(trajs)
        fm_bad = compile_analytical_fields("Bz = 1.0e-8 * sqrt(0.5 - z)")
        p_ok = ParticleSpec(); p_ok.z0 = -0.5
        p_fail = ParticleSpec(); p_fail.z0 = 0.4; p_fail.vz0 = 1.0
        custom_bad = CustomConfig(); custom_bad.t_end = 5.0
        _, _, err_bad = run_custom_ensemble!(
            trajs, tidxs, params, custom_bad, ParticleSpec[p_ok, p_fail], bc, fm_bad;
            solver_cfg = sc,
        )
        @test !isempty(err_bad)
        @test length(trajs) == prev_len
        @test trajs[1].ts == prev_ts1

        # >8 particles all compute guiding centers; >16 particles all appear in All plots
        batch_20 = generate_particle_batch(
            base, Int32(TestParticleGUI.BATCH_PITCH), 20, 15.0, 85.0,
        )
        trajs20 = TrajectoryData[]
        tidxs20 = Int32[]
        _, _, err20 = run_custom_ensemble!(
            trajs20, tidxs20, params, custom, batch_20, bc, fm;
            solver_cfg = sc, selected_particle = Int32(1),
        )
        @test isempty(err20)
        @test length(trajs20) == 20
        @test all(d -> d.has_gc, trajs20)

        app20 = AppState(; scenario = Int32(2), setup_mode = Int32(2))
        app20.particles = batch_20
        TestParticleGUI._rebuild_particle_ui_cache!(app20)
        TestParticleGUI.refresh_simulation!(app20)
        @test app20.plot_scope == Int32(1)
        for pm in Int32(1):Int32(3)
            app20.plot_mode = pm
            TestParticleGUI.update_plot_views!(app20)
            expected = pm == Int32(3) ? 21 : 20
            @test length(app20.series_views) == expected
        end

        # Safe sample VTK save failure handling
        mktempdir() do tmp
            blocker = joinpath(tmp, "not_a_dir")
            write(blocker, "file")
            bad_vtk = joinpath(blocker, "sub", "sample.vtk")
            @test !TestParticleGUI._save_and_load_sample_vtk!(app20, bad_vtk)
            @test !isempty(app20.field_bundle.error_msg)
            @test !isempty(app20.data.error_msg)
        end
    end

    @testset "Trajectory VTK export" begin
        mktempdir() do tmp
            p_base = TrajectoryData()
            p_base.ts = [0.0, 0.5, 1.0]
            p_base.xs = [1.0, 2.0, 3.0]
            p_base.ys = [0.0, 0.5, 1.0]
            p_base.zs = [-1.0, 0.0, 1.0]
            p_base.vxs = [100.0, 200.0, 300.0]
            p_base.vys = [-10.0, 0.0, 10.0]
            p_base.vzs = [5.0, 6.0, 7.0]
            p_base.energy = [2.0, 2.5, 3.0]
            p_base.bmag = [4.0, 5.0, 6.0]
            p_base.periodic_breaks = [false, false, false]
            p_base.length_unit = "Re"
            p_base.length_scale = 0.5
            p_base.energy_unit = "keV"
            p_base.b_unit = "mT"
            p_base.has_gc = true
            p_base.gc_ts = [0.0, 1.0]
            p_base.gc_xs = [1.5, 2.5]
            p_base.gc_ys = [0.25, 0.75]
            p_base.gc_zs = [0.0, 0.5]
            p_base.exit_fate = TestParticleGUI.FATE_OUTER_BOUNDARY

            vtp_nogc = joinpath(tmp, "orbit_nogc.vtp")
            write_trajectory(vtp_nogc, p_base; include_gc = false)
            @test isfile(vtp_nogc)
            @test !isfile(joinpath(tmp, "orbit_nogc_gc.vtp"))

            vtp_str = read(vtp_nogc, String)
            @test occursin("type=\"PolyData\"", vtp_str)
            @test occursin("NumberOfPoints=\"3\"", vtp_str)
            @test occursin("NumberOfVerts=\"0\"", vtp_str)
            @test occursin("NumberOfLines=\"1\"", vtp_str)
            @test occursin("Name=\"t_s\"", vtp_str)
            @test occursin("Name=\"velocity_m_s\"", vtp_str)
            @test occursin("Name=\"energy_eV\"", vtp_str)
            @test occursin("Name=\"Bmag_T\"", vtp_str)
            @test occursin("Name=\"particle_id\"", vtp_str)
            @test occursin("Name=\"exit_fate\"", vtp_str)
            @test occursin("2000.0 2500.0 3000.0", vtp_str)
            @test occursin("0.004 0.005 0.006", vtp_str)
            @test occursin("2.0 0.0 -2.0 4.0 1.0 0.0 6.0 2.0 2.0", vtp_str)

            vtp_gc = joinpath(tmp, "orbit_withgc.vtp")
            write_trajectory_vtp(vtp_gc, p_base; include_gc = true)
            gc_vtp_path = joinpath(tmp, "orbit_withgc_gc.vtp")
            @test isfile(vtp_gc)
            @test isfile(gc_vtp_path)
            gc_vtp_str = read(gc_vtp_path, String)
            @test occursin("NumberOfPoints=\"2\"", gc_vtp_str)
            @test occursin("NumberOfLines=\"1\"", gc_vtp_str)
            @test occursin("3.0 0.5 0.0 5.0 1.5 1.0", gc_vtp_str)

            vtk_gc = joinpath(tmp, "orbit_withgc.vtk")
            write_trajectory(vtk_gc, p_base; include_gc = true)
            gc_vtk_path = joinpath(tmp, "orbit_withgc_gc.vtk")
            @test isfile(vtk_gc)
            @test isfile(gc_vtk_path)
            raw_vtk = read(vtk_gc)
            raw_str = String(copy(raw_vtk))
            @test occursin("DATASET POLYDATA", raw_str)
            @test occursin("BINARY", raw_str)
            @test occursin("POINTS 3 double", raw_str)
            @test occursin("LINES 1 4", raw_str)
            @test occursin("POINT_DATA 3", raw_str)
            @test occursin("SCALARS t_s double 1", raw_str)
            @test occursin("VECTORS velocity_m_s double", raw_str)
            @test occursin("SCALARS energy_eV double 1", raw_str)
            @test occursin("SCALARS Bmag_T double 1", raw_str)
            @test occursin("CELL_DATA 1", raw_str)
            @test occursin("SCALARS particle_id int 1", raw_str)
            @test occursin("SCALARS exit_fate int 1", raw_str)
            # Check big-endian Float64 point x[1] = 2.0 right after "POINTS 3 double\n"
            pts_tok = codeunits("POINTS 3 double\n")
            pts_rng = findfirst(pts_tok, raw_vtk)
            @test pts_rng !== nothing
            off = last(pts_rng) + 1
            x0_be = ntoh(reinterpret(Float64, raw_vtk[off:(off + 7)])[1])
            @test x0_be ≈ 2.0

            # Periodic break splitting + 1-pt Verts + CellData ordering (Verts before Lines)
            p_brk = TrajectoryData()
            p_brk.ts = [0.0, 0.1, 0.2, 0.3, 0.4]
            p_brk.xs = [0.0, 1.0, 2.0, 3.0, 4.0]
            p_brk.ys = zeros(5)
            p_brk.zs = zeros(5)
            p_brk.vxs = ones(5)
            p_brk.vys = zeros(5)
            p_brk.vzs = zeros(5)
            p_brk.energy = ones(5)
            p_brk.bmag = ones(5)
            p_brk.periodic_breaks = [false, false, true, false, false]
            p_brk.exit_fate = TestParticleGUI.FATE_MAX_STEPS

            p_single = TrajectoryData()
            p_single.ts = [0.0]
            p_single.xs = [9.0]
            p_single.ys = [0.0]
            p_single.zs = [0.0]
            p_single.vxs = [1.0]
            p_single.vys = [0.0]
            p_single.vzs = [0.0]
            p_single.energy = [1.0]
            p_single.bmag = [1.0]
            p_single.periodic_breaks = [false]
            p_single.exit_fate = TestParticleGUI.FATE_ACTIVE

            split_vtp = joinpath(tmp, "split_cells.vtp")
            write_trajectory_vtp(split_vtp, TrajectoryData[p_brk, p_single])
            split_str = read(split_vtp, String)
            @test occursin("NumberOfPoints=\"6\"", split_str)
            @test occursin("NumberOfVerts=\"1\"", split_str)
            @test occursin("NumberOfLines=\"2\"", split_str)
            @test occursin("Name=\"particle_id\" format=\"ascii\">2 1 1</DataArray>", split_str)
            @test occursin("Name=\"exit_fate\" format=\"ascii\">0 5 5</DataArray>", split_str)

            split_vtk = joinpath(tmp, "split_cells.vtk")
            write_trajectory_vtk(split_vtk, TrajectoryData[p_brk, p_single])
            split_vtk_raw = read(split_vtk)
            split_vtk_str = String(copy(split_vtk_raw))
            @test occursin("VERTICES 1 2", split_vtk_str)
            @test occursin("LINES 2 7", split_vtk_str)
            @test occursin("CELL_DATA 3", split_vtk_str)

            # AppState ensemble All vs Selected + failure safety
            app_exp = AppState(; scenario = Int32(1))
            app_exp.setup_mode = Int32(TestParticleGUI.SETUP_CUSTOM)
            p1 = ParticleSpec()
            p1.vy0 = 1.0
            p2 = ParticleSpec()
            p2.vy0 = 1.5
            p2.ek_ev = 2.0e4
            p2.pitch_deg = 45.0
            app_exp.particles = ParticleSpec[p1, p2]
            app_exp.selected_particle = Int32(2)
            TestParticleGUI.refresh_simulation!(app_exp)
            @test length(app_exp.trajectories) == 2

            all_vtp = joinpath(tmp, "ensemble_all.vtp")
            app_exp.export_scope = Int32(1)
            @test TestParticleGUI._export_trajectories_to_path!(app_exp, all_vtp)
            @test !app_exp.export_status_is_err
            @test occursin("NumberOfLines=\"2\"", read(all_vtp, String))

            sel_vtp = joinpath(tmp, "ensemble_sel.vtp")
            app_exp.export_scope = Int32(2)
            @test TestParticleGUI._export_trajectories_to_path!(app_exp, sel_vtp)
            sel_str = read(sel_vtp, String)
            @test occursin("NumberOfLines=\"1\"", sel_str)
            @test occursin("Name=\"particle_id\" format=\"ascii\">2</DataArray>", sel_str)

            # Disabled particle omits entry: selected_particle resolves via traj_particle_indices
            app_dis = AppState(; scenario = Int32(1))
            app_dis.setup_mode = Int32(TestParticleGUI.SETUP_CUSTOM)
            dp1 = ParticleSpec()
            dp2 = ParticleSpec()
            dp2.enabled = false
            dp3 = ParticleSpec()
            dp3.vy0 = 1.0
            dp4 = ParticleSpec()
            dp4.vy0 = 2.0
            app_dis.particles = ParticleSpec[dp1, dp2, dp3, dp4]
            TestParticleGUI.refresh_simulation!(app_dis)
            @test app_dis.traj_particle_indices == Int32[1, 3, 4]

            app_dis.export_scope = Int32(2)
            app_dis.selected_particle = Int32(3)
            dis_sel3_vtp = joinpath(tmp, "disabled_sel3.vtp")
            @test TestParticleGUI._export_trajectories_to_path!(app_dis, dis_sel3_vtp)
            sel3_str = read(dis_sel3_vtp, String)
            @test occursin("NumberOfLines=\"1\"", sel3_str)
            @test occursin("Name=\"particle_id\" format=\"ascii\">3</DataArray>", sel3_str)
            e3 = app_dis.trajectories[2].energy[1] *
                TestParticleGUI._energy_unit_to_ev(app_dis.trajectories[2].energy_unit)
            @test occursin("Name=\"energy_eV\" format=\"ascii\">" * string(e3), sel3_str)

            app_dis.selected_particle = Int32(2)
            dis_sel2_vtp = joinpath(tmp, "disabled_sel2.vtp")
            @test !TestParticleGUI._export_trajectories_to_path!(app_dis, dis_sel2_vtp)
            @test app_dis.export_status_is_err
            @test !isfile(dis_sel2_vtp)

            # Error handling on unwritable path and empty trajectory set
            blocker = joinpath(tmp, "blocker")
            write(blocker, "file")
            @test !TestParticleGUI._export_trajectories_to_path!(
                app_exp, joinpath(blocker, "sub", "fail.vtp"),
            )
            @test app_exp.export_status_is_err

            empty!(app_exp.trajectories)
            empty!(app_exp.data.xs)
            @test !TestParticleGUI._export_trajectories_to_path!(
                app_exp, joinpath(tmp, "empty.vtp"),
            )
            @test app_exp.export_status_is_err

            # Headless CLI --export support for both .vtp and .vtk
            cli_vtp = joinpath(tmp, "cli_out.vtp")
            @test run_gui(;
                args = String["--headless", "--scenario=1", "--export=" * cli_vtp],
            ) == Cint(0)
            @test isfile(cli_vtp) && filesize(cli_vtp) > 0
            @test isfile(joinpath(tmp, "cli_out_gc.vtp"))

            cli_vtk = joinpath(tmp, "cli_out.vtk")
            @test run_gui(;
                args = String["--headless", "--scenario=2", "--export=" * cli_vtk],
            ) == Cint(0)
            @test isfile(cli_vtk) && filesize(cli_vtk) > 0

            @test run_gui(;
                args = String[
                    "--headless",
                    "--frames=2",
                    "--export=" * joinpath(blocker, "sub", "fail_frames.vtp"),
                ],
            ) == Cint(1)

            # Display tab screenshot renders cleanly with Export Trajectory controls
            disp_png = joinpath(tmp, "display_export.png")
            @test render_screenshot(disp_png; sidebar_tab = Int32(4))
            @test isfile(disp_png) && filesize(disp_png) > 1024
        end
    end

    @testset "JSON and Base64 codec" begin
        obj = TestParticleGUI.j_obj(
            "name" => TestParticleGUI.j_str("Test\"line\n\\slash"),
            "n_int" => TestParticleGUI.j_int(42),
            "n_neg" => TestParticleGUI.j_int(-7),
            "n_flt" => TestParticleGUI.j_num(3.25),
            "n_nan" => TestParticleGUI.j_num(NaN),
            "flag" => TestParticleGUI.j_bool(true),
            "arr" => TestParticleGUI.j_arr(
                TestParticleGUI.JsonVal[
                    TestParticleGUI.j_num(1.0),
                    TestParticleGUI.j_num(2.0),
                    TestParticleGUI.j_num(-3.5),
                ],
            ),
        )
        encoded = TestParticleGUI.json_string(obj)
        ok, err, dec = TestParticleGUI.json_parse(encoded)
        @test ok && isempty(err)
        @test TestParticleGUI.j_str_field(dec, "name") == "Test\"line\n\\slash"
        @test TestParticleGUI.j_i64_field(dec, "n_int") == Int64(42)
        @test TestParticleGUI.j_i64_field(dec, "n_neg") == Int64(-7)
        @test TestParticleGUI.j_f64_field(dec, "n_flt") ≈ 3.25
        @test TestParticleGUI.j_get(dec, "n_nan").kind == TestParticleGUI.J_NULL
        @test TestParticleGUI.j_bool_field(dec, "flag") == true
        okv, v3 = TestParticleGUI.j_vec3_field(dec, "arr")
        @test okv && v3.x ≈ 1.0 && v3.y ≈ 2.0 && v3.z ≈ -3.5

        # Unicode escapes + UTF-16 surrogate pair
        ok_u, _, dec_u = TestParticleGUI.json_parse("{\"s\":\"\\u0041\\uD83D\\uDE80\"}")
        @test ok_u && TestParticleGUI.j_str_field(dec_u, "s") == "A🚀"

        # Malformed and deep nesting errors
        for bad in ("", "{", "{\"a\":}", "[1, 2", "\"unterminated", "01", "{\"a\":1} extra")
            ok_b, err_b, _ = TestParticleGUI.json_parse(bad)
            @test !ok_b && !isempty(err_b)
        end
        deep_json = "["^70 * "0" * "]"^70
        ok_d, _, _ = TestParticleGUI.json_parse(deep_json)
        @test !ok_d

        # Base64 RFC 4648 vectors
        @test TestParticleGUI.base64_encode(UInt8[]) == ""
        @test TestParticleGUI.base64_encode(Vector{UInt8}(codeunits("f"))) == "Zg=="
        @test TestParticleGUI.base64_encode(Vector{UInt8}(codeunits("fo"))) == "Zm8="
        @test TestParticleGUI.base64_encode(Vector{UInt8}(codeunits("foo"))) == "Zm9v"
        @test TestParticleGUI.base64_encode(Vector{UInt8}(codeunits("foobar"))) == "Zm9vYmFy"
    end

    @testset "Agent tools, persistence, and undo" begin
        mktempdir() do tmp
            # Fresh install defaults: auto_start=false, require_auth=true
            auto0, req_auth0, port0 = TestParticleGUI.load_agent_prefs(tmp)
            @test !auto0 && req_auth0 && port0 == TestParticleGUI.MCP_DEFAULT_PORT
            tok1 = TestParticleGUI.load_or_create_agent_token(tmp)
            @test length(tok1) == 32
            @test TestParticleGUI.load_or_create_agent_token(tmp) == tok1
            @test TestParticleGUI.save_agent_prefs!(tmp, true, false, UInt16(47321))
            auto1, req_auth1, _ = TestParticleGUI.load_agent_prefs(tmp)
            @test auto1 && !req_auth1

            app = AppState(; scenario = Int32(1))
            @test !app.mcp.active

            # CSPRNG produces distinct 32-char lowercase hex secrets
            s1 = TestParticleGUI._generate_secret_hex()
            s2 = TestParticleGUI._generate_secret_hex()
            @test length(s1) == 32 && length(s2) == 32 && s1 != s2
            @test all(c -> ('0' <= c <= '9') || ('a' <= c <= 'f'), s1)

            # get_state
            is_err, c_state = TestParticleGUI.dispatch_agent_tool!(
                app, "get_state", TestParticleGUI.j_obj(),
            )
            @test !is_err
            ok_s, _, st_val = TestParticleGUI.json_parse(
                TestParticleGUI.j_str_field(c_state.arr[1], "text"),
            )
            @test ok_s && TestParticleGUI.j_str_field(st_val, "setup_mode") == "Preset"

            # set_preset
            is_err, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_preset",
                TestParticleGUI.j_obj(
                    "scenario" => TestParticleGUI.j_str("ExB Drift"),
                    "species" => TestParticleGUI.j_str("Electron"),
                    "ex_nv_m" => TestParticleGUI.j_num(2.0),
                    "bz_nt" => TestParticleGUI.j_num(15.0),
                    "t_end" => TestParticleGUI.j_num(20.0),
                ),
            )
            @test !is_err
            @test app.params.scenario == Int32(TestParticleGUI.SCENARIO_EXB)
            @test app.params.species == Int32(2)
            @test app.params.p1 ≈ 2.0

            # set_field analytical (compile error does not mutate state or push undo)
            undo_before_bad = length(app.agent_undo_stack)
            is_err_bad, c_bad = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_field",
                TestParticleGUI.j_obj(
                    "source" => TestParticleGUI.j_str("analytical"),
                    "code" => TestParticleGUI.j_str("Ex = 1.0"),
                ),
            )
            @test is_err_bad
            @test !isempty(TestParticleGUI.j_str_field(c_bad.arr[1], "text"))
            @test app.setup_mode == Int32(TestParticleGUI.SETUP_PRESET)
            @test length(app.agent_undo_stack) == undo_before_bad

            # Rejected set_preset / set_particles do not mutate state or push undo
            is_err_sp, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_preset",
                TestParticleGUI.j_obj(
                    "scenario" => TestParticleGUI.j_str("Earth Dipole"),
                    "species" => TestParticleGUI.j_str("NoSuchSpecies"),
                ),
            )
            @test is_err_sp
            @test app.params.scenario == Int32(TestParticleGUI.SCENARIO_EXB)
            @test length(app.agent_undo_stack) == undo_before_bad

            is_err_part, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_particles",
                TestParticleGUI.j_obj(
                    "particles" => TestParticleGUI.j_arr(
                        TestParticleGUI.JsonVal[
                            TestParticleGUI.j_obj(
                                "species" => TestParticleGUI.j_str("Unknown"),
                            ),
                        ],
                    ),
                ),
            )
            @test is_err_part
            @test app.setup_mode == Int32(TestParticleGUI.SETUP_PRESET)
            @test length(app.agent_undo_stack) == undo_before_bad

            bottle_code = """
            L = 2.0
            b0 = 1.0e-8
            Bx = -b0 * x * z / L^2
            By = -b0 * y * z / L^2
            Bz = b0 * (1.0 + (z / L)^2)
            """
            is_err, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_field",
                TestParticleGUI.j_obj(
                    "source" => TestParticleGUI.j_str("analytical"),
                    "code" => TestParticleGUI.j_str(bottle_code),
                ),
            )
            @test !is_err
            @test app.setup_mode == Int32(TestParticleGUI.SETUP_CUSTOM)
            @test app.field_source == Int32(TestParticleGUI.FIELD_ANALYTICAL)

            # Resolved species charge/mass serialized cleanly & custom_synced_preset undo
            app.custom_synced_preset = true
            app.custom_user_edited = false
            is_err_el, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_particles",
                TestParticleGUI.j_obj(
                    "particles" => TestParticleGUI.j_arr(
                        TestParticleGUI.JsonVal[
                            TestParticleGUI.j_obj(
                                "species" => TestParticleGUI.j_str("Electron"),
                                "ek_ev" => TestParticleGUI.j_num(10.0),
                            ),
                        ],
                    ),
                ),
            )
            @test !is_err_el
            @test !app.custom_synced_preset && app.custom_user_edited
            is_err_gs, c_el = TestParticleGUI.dispatch_agent_tool!(
                app, "get_state", TestParticleGUI.j_obj(),
            )
            @test !is_err_gs
            ok_gs, _, gs_val = TestParticleGUI.json_parse(
                TestParticleGUI.j_str_field(c_el.arr[1], "text"),
            )
            @test ok_gs
            p0_el = TestParticleGUI.j_get(
                TestParticleGUI.j_get(gs_val, "custom"), "particles",
            ).arr[1]
            @test TestParticleGUI.j_str_field(p0_el, "species") == "Electron"
            @test TestParticleGUI.j_f64_field(p0_el, "q_c") ≈ TestParticleGUI.Q_ELECTRON
            @test TestParticleGUI.j_f64_field(p0_el, "m_kg") ≈ TestParticleGUI.M_ELECTRON
            ok_u_el, _ = TestParticleGUI.undo_agent_edit!(app)
            @test ok_u_el && app.custom_synced_preset && !app.custom_user_edited

            # set_particles batch sweep (restoring custom_synced_preset=false after undo)
            is_err, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_particles",
                TestParticleGUI.j_obj(
                    "relativistic" => TestParticleGUI.j_bool(false),
                    "t_end" => TestParticleGUI.j_num(10.0),
                    "batch" => TestParticleGUI.j_obj(
                        "param" => TestParticleGUI.j_str("pitch"),
                        "count" => TestParticleGUI.j_int(4),
                        "min" => TestParticleGUI.j_num(20.0),
                        "max" => TestParticleGUI.j_num(80.0),
                        "base" => TestParticleGUI.j_obj(
                            "species" => TestParticleGUI.j_str("Proton"),
                            "position" => TestParticleGUI.j_arr(
                                TestParticleGUI.JsonVal[
                                    TestParticleGUI.j_num(0.2),
                                    TestParticleGUI.j_num(0.0),
                                    TestParticleGUI.j_num(0.0),
                                ],
                            ),
                            "ek_ev" => TestParticleGUI.j_num(0.5),
                        ),
                    ),
                ),
            )
            @test !is_err
            @test length(app.particles) == 4
            @test length(app.trajectories) == 4

            # set_solver + set_boundary (invalid does not mutate or push undo)
            undo_sv = length(app.agent_undo_stack)
            is_err_sv, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_solver",
                TestParticleGUI.j_obj(
                    "pusher" => TestParticleGUI.j_str("MB6"),
                    "step_mode" => TestParticleGUI.j_str("Adaptive"),
                    "use_dt_bounds" => TestParticleGUI.j_bool(true),
                    "dt_min" => TestParticleGUI.j_num(1.0),
                    "dt_max" => TestParticleGUI.j_num(0.1),
                ),
            )
            @test is_err_sv
            @test app.params.solver == Int32(TestParticleGUI.SOLVER_BORIS)
            @test length(app.agent_undo_stack) == undo_sv

            is_err, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_solver",
                TestParticleGUI.j_obj(
                    "pusher" => TestParticleGUI.j_str("MB4"),
                    "step_mode" => TestParticleGUI.j_str("Adaptive"),
                    "steps_per_gyro" => TestParticleGUI.j_int(24),
                    "max_steps" => TestParticleGUI.j_int(10_000),
                ),
            )
            @test !is_err
            @test app.params.solver == Int32(TestParticleGUI.SOLVER_MB4)

            # Vay and HigueraCary via MCP (aliases, flags, and invalid rejections)
            for (p_arg, exp_sv, exp_name) in (
                    ("Vay", Int32(TestParticleGUI.SOLVER_VAY), "Vay"),
                    (
                        "HigueraCary",
                        Int32(TestParticleGUI.SOLVER_HIGUERA_CARY),
                        "HigueraCary",
                    ),
                    (
                        "higuera-cary",
                        Int32(TestParticleGUI.SOLVER_HIGUERA_CARY),
                        "HigueraCary",
                    ),
                    ("HC", Int32(TestParticleGUI.SOLVER_HIGUERA_CARY), "HigueraCary"),
                )
                is_e_p, _ = TestParticleGUI.dispatch_agent_tool!(
                    app,
                    "set_solver",
                    TestParticleGUI.j_obj("pusher" => TestParticleGUI.j_str(p_arg)),
                )
                @test !is_e_p
                @test app.params.solver == exp_sv
                is_e_s, c_s = TestParticleGUI.dispatch_agent_tool!(
                    app, "get_state", TestParticleGUI.j_obj(),
                )
                @test !is_e_s
                ok_ps, _, ps_val = TestParticleGUI.json_parse(
                    TestParticleGUI.j_str_field(c_s.arr[1], "text"),
                )
                @test ok_ps
                sol_obj = TestParticleGUI.j_get(ps_val, "solver")
                cust_obj = TestParticleGUI.j_get(ps_val, "custom")
                @test TestParticleGUI.j_str_field(sol_obj, "pusher") == exp_name
                @test TestParticleGUI.j_bool_field(sol_obj, "relativistic_only", false)
                @test TestParticleGUI.j_bool_field(
                    cust_obj, "effective_relativistic", false,
                )
            end

            undo_bad_p = length(app.agent_undo_stack)
            prev_sv_p = app.params.solver
            for bad_p in ("", "NoSuchPusher")
                is_e_bp, _ = TestParticleGUI.dispatch_agent_tool!(
                    app,
                    "set_solver",
                    TestParticleGUI.j_obj("pusher" => TestParticleGUI.j_str(bad_p)),
                )
                @test is_e_bp
                @test app.params.solver == prev_sv_p
                @test length(app.agent_undo_stack) == undo_bad_p
            end

            for _ in 1:4
                ok_up, _ = TestParticleGUI.undo_agent_edit!(app)
                @test ok_up
            end
            @test app.params.solver == Int32(TestParticleGUI.SOLVER_MB4)

            undo_bc = length(app.agent_undo_stack)
            prev_bc_kind = app.bc.kind
            is_err_bc, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_boundary",
                TestParticleGUI.j_obj(
                    "kind" => TestParticleGUI.j_str("Absorbing Box"),
                    "lo" => TestParticleGUI.j_arr(
                        TestParticleGUI.JsonVal[
                            TestParticleGUI.j_num(2.0),
                            TestParticleGUI.j_num(-2.0),
                            TestParticleGUI.j_num(-2.0),
                        ],
                    ),
                    "hi" => TestParticleGUI.j_arr(
                        TestParticleGUI.JsonVal[
                            TestParticleGUI.j_num(1.0),
                            TestParticleGUI.j_num(2.0),
                            TestParticleGUI.j_num(2.0),
                        ],
                    ),
                ),
            )
            @test is_err_bc
            @test app.bc.kind == prev_bc_kind
            @test length(app.agent_undo_stack) == undo_bc

            is_err, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_boundary",
                TestParticleGUI.j_obj(
                    "kind" => TestParticleGUI.j_str("Absorbing Box"),
                    "lo" => TestParticleGUI.j_arr(
                        TestParticleGUI.JsonVal[
                            TestParticleGUI.j_num(-3.0),
                            TestParticleGUI.j_num(-3.0),
                            TestParticleGUI.j_num(-3.0),
                        ],
                    ),
                    "hi" => TestParticleGUI.j_arr(
                        TestParticleGUI.JsonVal[
                            TestParticleGUI.j_num(3.0),
                            TestParticleGUI.j_num(3.0),
                            TestParticleGUI.j_num(3.0),
                        ],
                    ),
                ),
            )
            @test !is_err

            # eval_field
            is_err, c_ef = TestParticleGUI.dispatch_agent_tool!(
                app,
                "eval_field",
                TestParticleGUI.j_obj(
                    "points" => TestParticleGUI.j_arr(
                        TestParticleGUI.JsonVal[
                            TestParticleGUI.j_arr(
                                TestParticleGUI.JsonVal[
                                    TestParticleGUI.j_num(1.0),
                                    TestParticleGUI.j_num(0.0),
                                    TestParticleGUI.j_num(2.0),
                                ],
                            ),
                        ],
                    ),
                ),
            )
            @test !is_err
            ok_ef, _, ef_val = TestParticleGUI.json_parse(
                TestParticleGUI.j_str_field(c_ef.arr[1], "text"),
            )
            @test ok_ef
            r0_ef = TestParticleGUI.j_get(ef_val, "results").arr[1]
            @test TestParticleGUI.j_get(r0_ef, "B_T").arr[3].n ≈ 2.0e-8

            # analyze_trajectories with downsampled samples
            is_err, c_an = TestParticleGUI.dispatch_agent_tool!(
                app,
                "analyze_trajectories",
                TestParticleGUI.j_obj(
                    "include_samples" => TestParticleGUI.j_bool(true),
                    "max_points" => TestParticleGUI.j_int(25),
                ),
            )
            @test !is_err
            ok_an, _, an_val = TestParticleGUI.json_parse(
                TestParticleGUI.j_str_field(c_an.arr[1], "text"),
            )
            @test ok_an && TestParticleGUI.j_i64_field(an_val, "count") == Int64(4)
            tr1 = TestParticleGUI.j_get(an_val, "trajectories").arr[1]
            @test length(
                TestParticleGUI.j_get(TestParticleGUI.j_get(tr1, "samples"), "t_s").arr,
            ) <= 25

            # Out-of-range Int32 particle_id returns tool error cleanly (no InexactError)
            is_err_pid, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "analyze_trajectories",
                TestParticleGUI.j_obj("particle_id" => TestParticleGUI.j_int(2147483648)),
            )
            @test is_err_pid

            # Rejected set_view does not partially mutate plot_mode
            prev_pm = app.plot_mode
            is_err_view, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_view",
                TestParticleGUI.j_obj(
                    "plot_mode" => TestParticleGUI.j_str("Field Slice"),
                    "sidebar_tab" => TestParticleGUI.j_str("NonexistentTab"),
                ),
            )
            @test is_err_view && app.plot_mode == prev_pm

            # set_view (field slice + camera)
            is_err, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_view",
                TestParticleGUI.j_obj(
                    "plot_mode" => TestParticleGUI.j_str("Field Slice"),
                    "slice_plane" => TestParticleGUI.j_str("X-Z"),
                    "camera" => TestParticleGUI.j_obj("zoom" => TestParticleGUI.j_num(1.2)),
                ),
            )
            @test !is_err && app.plot_mode == Int32(4)

            # capture_screenshot (save + inline base64 image)
            shot_path = joinpath(tmp, "agent_shot.png")
            is_err, c_shot = TestParticleGUI.dispatch_agent_tool!(
                app,
                "capture_screenshot",
                TestParticleGUI.j_obj(
                    "path" => TestParticleGUI.j_str(shot_path),
                    "width" => TestParticleGUI.j_int(480),
                    "height" => TestParticleGUI.j_int(320),
                ),
            )
            @test !is_err
            @test isfile(shot_path) && filesize(shot_path) > 1000
            @test length(c_shot.arr) == 2
            @test TestParticleGUI.j_str_field(c_shot.arr[2], "type") == "image"
            @test startswith(TestParticleGUI.j_str_field(c_shot.arr[2], "data"), "iVBOR")

            # export_outputs: vtp, vtk, plot_csv, plot_png
            is_err, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_view",
                TestParticleGUI.j_obj("plot_mode" => TestParticleGUI.j_str("Energy(t)")),
            )
            @test !is_err
            for (kind, fname) in (
                    ("trajectory_vtp", "out.vtp"),
                    ("trajectory_vtk", "out.vtk"),
                    ("plot_csv", "out.csv"),
                    ("plot_png", "out_plot.png"),
                )
                dst = joinpath(tmp, fname)
                is_e, _ = TestParticleGUI.dispatch_agent_tool!(
                    app,
                    "export_outputs",
                    TestParticleGUI.j_obj(
                        "kind" => TestParticleGUI.j_str(kind),
                        "path" => TestParticleGUI.j_str(dst),
                    ),
                )
                @test !is_e && isfile(dst) && filesize(dst) > 0
            end

            # set_field from VTK file + use_grid_bounds
            sample_vtk = joinpath(tmp, "grid.vtk")
            write_sample_field(sample_vtk)
            is_err, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_field",
                TestParticleGUI.j_obj(
                    "source" => TestParticleGUI.j_str("file"),
                    "path" => TestParticleGUI.j_str(sample_vtk),
                    "interp_order" => TestParticleGUI.j_str("cubic"),
                    "use_grid_bounds" => TestParticleGUI.j_bool(true),
                ),
            )
            @test !is_err && app.field_bundle.has_grid_bounds

            # Unwritable plot_csv path returns tool error cleanly without throwing IOError
            is_err_io, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "export_outputs",
                TestParticleGUI.j_obj(
                    "kind" => TestParticleGUI.j_str("plot_csv"),
                    "path" => TestParticleGUI.j_str(joinpath(shot_path, "nested.csv")),
                ),
            )
            @test is_err_io

            # Invalid file field leaves existing field_bundle and undo stack intact
            undo_f = length(app.agent_undo_stack)
            is_err_f, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_field",
                TestParticleGUI.j_obj(
                    "source" => TestParticleGUI.j_str("file"),
                    "path" => TestParticleGUI.j_str(joinpath(tmp, "does_not_exist.vtk")),
                ),
            )
            @test is_err_f
            @test app.field_source == Int32(TestParticleGUI.FIELD_FILE)
            @test length(app.agent_undo_stack) == undo_f

            # Undo restores previous state step-by-step
            n_before = length(app.agent_undo_stack)
            @test n_before > 0
            while !isempty(app.agent_undo_stack)
                ok_undo, _ = TestParticleGUI.undo_agent_edit!(app)
                @test ok_undo
            end
            @test app.setup_mode == Int32(TestParticleGUI.SETUP_PRESET)
            @test app.params.scenario == Int32(1)
        end
    end

    @testset "MCP Streamable HTTP and stdio bridge" begin
        function _test_http_roundtrip!(
                ep::Strata.IOPollEndpoint,
                srv::TestParticleGUI.McpServer,
                app::AppState,
                raw_req::String,
            )
            req_bytes = Vector{UInt8}(codeunits(raw_req))
            off = 0
            tot = length(req_bytes)
            deadline = time_ns() + UInt64(5_000_000_000)
            while off < tot && time_ns() < deadline
                TestParticleGUI.mcp_server_poll!(srv, app)
                if Strata.io_poll_writable(ep)
                    w = Strata.io_send_tcp(ep, req_bytes, off, tot - off)
                    w < 0 && error("client send failed")
                    off += w
                end
            end
            off == tot || error("client send timeout")

            rx = UInt8[]
            eof = false
            while time_ns() < deadline
                TestParticleGUI.mcp_server_poll!(srv, app)
                nr = Strata.io_poll_read!(ep; timeout_ms = Int32(2))
                if nr > 0
                    old_n = length(rx)
                    resize!(rx, old_n + nr)
                    @inbounds for i in 1:nr
                        rx[old_n + i] = ep.rx_buf[i]
                    end
                elseif nr < 0
                    eof = true
                end
                done, status, body = TestParticleGUI._parse_http_client_response(
                    rx, length(rx), eof,
                )
                done && return status, body
                eof && break
            end
            error("client recv timeout")
        end

        mktempdir() do tmp
            app = AppState(; scenario = Int32(1))
            app.mcp.config_dir = tmp
            app.mcp.require_auth = true
            @test TestParticleGUI.mcp_server_start!(app.mcp; port = UInt16(0), config_dir = tmp)
            @test app.mcp.active && app.mcp.port > UInt16(0)
            dfile = joinpath(tmp, "agent.json")
            @test isfile(dfile)

            try
                ep = Strata.IOPollEndpoint(; rx_capacity = 65536)
                @test Strata.io_open_tcp!(ep, "127.0.0.1", app.mcp.port; timeout_ms = Int32(1000))
                try
                    host_h = "Host: 127.0.0.1:" * string(app.mcp.port)
                    # GET /health
                    st, body = _test_http_roundtrip!(
                        ep, app.mcp, app,
                        "GET /health HTTP/1.1\r\n" * host_h * "\r\n\r\n",
                    )
                    @test st == 200
                    @test occursin("\"status\":\"ok\"", body)

                    # Missing auth -> 401
                    st401, _ = _test_http_roundtrip!(
                        ep, app.mcp, app,
                        "POST /mcp HTTP/1.1\r\n" * host_h *
                            "\r\nContent-Length: 2\r\n\r\n{}",
                    )
                    @test st401 == 401

                    # Bad Origin -> 403 (server closes connection; test on a separate socket)
                    ep_bad = Strata.IOPollEndpoint(; rx_capacity = 65536)
                    @test Strata.io_open_tcp!(
                        ep_bad, "127.0.0.1", app.mcp.port; timeout_ms = Int32(1000),
                    )
                    try
                        st403, _ = _test_http_roundtrip!(
                            ep_bad, app.mcp, app,
                            "POST /mcp HTTP/1.1\r\n" * host_h *
                                "\r\nOrigin: https://evil.example\r\nAuthorization: Bearer " *
                                app.mcp.token * "\r\nContent-Length: 2\r\n\r\n{}",
                        )
                        @test st403 == 403
                    finally
                        Strata.io_close!(ep_bad)
                    end

                    # GET /mcp -> 405
                    st405, _ = _test_http_roundtrip!(
                        ep, app.mcp, app,
                        "GET /mcp HTTP/1.1\r\n" * host_h * "\r\nAuthorization: Bearer " *
                            app.mcp.token * "\r\n\r\n",
                    )
                    @test st405 == 405

                    # Full MCP sequence on keep-alive connection
                    function _mcp_post(json_body::String)
                        hdr = "POST /mcp HTTP/1.1\r\n" * host_h *
                            "\r\nContent-Type: application/json\r\nAuthorization: Bearer " *
                            app.mcp.token * "\r\nContent-Length: " *
                            string(ncodeunits(json_body)) * "\r\n\r\n"
                        return _test_http_roundtrip!(ep, app.mcp, app, hdr * json_body)
                    end

                    st_init, b_init = _mcp_post(
                        "{\"jsonrpc\":\"2.0\",\"id\":1,\"method\":\"initialize\"," *
                            "\"params\":{\"protocolVersion\":\"2025-03-26\"}}",
                    )
                    @test st_init == 200 &&
                        occursin("testparticle-gui", b_init) &&
                        occursin(TestParticleGUI.MCP_SERVER_VERSION, b_init)

                    st_notif, _ = _mcp_post(
                        "{\"jsonrpc\":\"2.0\",\"method\":\"notifications/initialized\"}",
                    )
                    @test st_notif == 202

                    st_list, b_list = _mcp_post(
                        "{\"jsonrpc\":\"2.0\",\"id\":2,\"method\":\"tools/list\"}",
                    )
                    @test st_list == 200
                    for tname in (
                            "get_state", "set_preset", "set_field", "set_particles",
                            "set_solver", "set_boundary", "analyze_trajectories",
                            "eval_field", "set_view", "capture_screenshot", "export_outputs",
                            "Vay", "HigueraCary",
                        )
                        @test occursin(tname, b_list)
                    end

                    # Large PNG screenshot streams cleanly over keep-alive TCP
                    st_shot, b_shot = _mcp_post(
                        "{\"jsonrpc\":\"2.0\",\"id\":3,\"method\":\"tools/call\"," *
                            "\"params\":{\"name\":\"capture_screenshot\"," *
                            "\"arguments\":{\"width\":400,\"height\":300}}}",
                    )
                    @test st_shot == 200
                    ok_r, _, r_val = TestParticleGUI.json_parse(b_shot)
                    @test ok_r
                    res_obj = TestParticleGUI.j_get(r_val, "result")
                    @test !TestParticleGUI.j_bool_field(res_obj, "isError", true)
                    @test length(TestParticleGUI.j_get(res_obj, "content").arr) == 2

                    # Content-Length integer overflow (typemax(Int)) -> 413 cleanly
                    raw_overflow = Vector{UInt8}(
                        codeunits(
                            "POST /mcp HTTP/1.1\r\n" * host_h *
                                "\r\nContent-Length: " * string(typemax(Int)) * "\r\n\r\n",
                        ),
                    )
                    done_cli, _, _ = TestParticleGUI._parse_http_client_response(
                        Vector{UInt8}(
                            codeunits(
                                "HTTP/1.1 200 OK\r\nContent-Length: " *
                                    string(typemax(Int)) * "\r\n\r\nok",
                            ),
                        ),
                        length(
                            codeunits(
                                "HTTP/1.1 200 OK\r\nContent-Length: " *
                                    string(typemax(Int)) * "\r\n\r\nok",
                            ),
                        ),
                        true,
                    )
                    @test !done_cli
                    ep_ovf = Strata.IOPollEndpoint(; rx_capacity = 65536)
                    @test Strata.io_open_tcp!(
                        ep_ovf, "127.0.0.1", app.mcp.port; timeout_ms = Int32(1000),
                    )
                    try
                        st413, _ = _test_http_roundtrip!(ep_ovf, app.mcp, app, String(raw_overflow))
                        @test st413 == 413
                    finally
                        Strata.io_close!(ep_ovf)
                    end

                    # _process_stdio_line! attaches to live GUI via agent.json
                    headless_box = AppState[]
                    # Pump server in a background task while stdio forwards synchronously
                    stop_pump = Ref(false)
                    pump_task = @async begin
                        while !stop_pump[]
                            TestParticleGUI.mcp_server_poll!(app.mcp, app)
                            sleep(0.002)
                        end
                    end
                    try
                        emit1, resp1 = TestParticleGUI._process_stdio_line!(
                            "{\"jsonrpc\":\"2.0\",\"id\":10,\"method\":\"tools/call\"," *
                                "\"params\":{\"name\":\"set_preset\"," *
                                "\"arguments\":{\"scenario\":\"Curvature Drift\"}}}",
                            headless_box,
                            tmp,
                        )
                        @test emit1 && occursin("Curvature Drift", resp1)
                        @test app.params.scenario == Int32(TestParticleGUI.SCENARIO_CURVATURE)
                        @test isempty(headless_box)

                        # Wrong token on live server returns JSON-RPC error, does NOT replay headless
                        saved_disc = read(dfile, String)
                        ok_d, _, dv = TestParticleGUI.json_parse(saved_disc)
                        @test ok_d
                        TestParticleGUI.j_set!(dv, "token", TestParticleGUI.j_str("wrongtoken123456"))
                        write(dfile, TestParticleGUI.json_string(dv) * "\n")
                        emit_401, resp_401 = TestParticleGUI._process_stdio_line!(
                            "{\"jsonrpc\":\"2.0\",\"id\":12,\"method\":\"tools/call\"," *
                                "\"params\":{\"name\":\"set_preset\"," *
                                "\"arguments\":{\"scenario\":\"Earth Dipole\"}}}",
                            headless_box,
                            tmp,
                        )
                        @test emit_401 && occursin("\"id\":12", resp_401) &&
                            occursin("-32000", resp_401) && occursin("401", resp_401)
                        @test app.params.scenario == Int32(TestParticleGUI.SCENARIO_CURVATURE)
                        @test isempty(headless_box)
                        write(dfile, saved_disc)
                    finally
                        stop_pump[] = true
                        wait(pump_task)
                    end
                finally
                    Strata.io_close!(ep)
                end

                # Modal render smoke check
                atlas = TestParticleGUI._load_gui_atlas()
                ui = UIContext(atlas, InputState())
                list = DrawList(65536)
                fb = Framebuffer(960, 600)
                metrics = AppMetrics(); metrics.fps = 60.0f0
                app.agent_modal_open = true
                TestParticleGUI.render_app!(list, app, ui, 960.0f0, 600.0f0, metrics)
                clear!(fb, dark_theme().bg)
                execute!(fb, list, atlas)
                modal_png = joinpath(tmp, "agent_modal.png")
                @test export_png(modal_png, fb) && filesize(modal_png) > 1000
                app.agent_modal_open = false
            finally
                TestParticleGUI.mcp_server_stop!(app.mcp)
            end
            @test !isfile(dfile)

            # Premature EOF / dropped connection after send does not replay to headless
            drop_listener = Strata.IOPollEndpoint(; rx_capacity = 256)
            @test Strata.io_listen_tcp!(drop_listener; host = "127.0.0.1", port = UInt16(0))
            try
                drop_port = Strata.io_local_port(drop_listener)
                write(
                    dfile,
                    TestParticleGUI.json_string(
                        TestParticleGUI.j_obj(
                            "pid" => TestParticleGUI.j_int(Int64(getpid())),
                            "port" => TestParticleGUI.j_int(Int64(drop_port)),
                            "require_auth" => TestParticleGUI.j_bool(false),
                        ),
                    ) * "\n",
                )
                drop_task = @async begin
                    deadline_d = time_ns() + UInt64(2_000_000_000)
                    ep_cli = Strata.IOPollEndpoint(; rx_capacity = 1024)
                    while time_ns() < deadline_d
                        if Strata.io_has_pending_accept(drop_listener)
                            Strata.io_accept_tcp!(drop_listener, ep_cli)
                            Strata.io_poll_read!(ep_cli; timeout_ms = Int32(200))
                            Strata.io_close!(ep_cli)
                            break
                        end
                        sleep(0.002)
                    end
                end
                headless_eof = AppState[]
                emit_eof, resp_eof = TestParticleGUI._process_stdio_line!(
                    "{\"jsonrpc\":\"2.0\",\"id\":13,\"method\":\"ping\"}",
                    headless_eof,
                    tmp,
                )
                wait(drop_task)
                @test emit_eof && occursin("\"id\":13", resp_eof) && occursin("-32000", resp_eof)
                @test isempty(headless_eof)
            finally
                Strata.io_close!(drop_listener)
                rm(dfile; force = true)
            end

            # Discovery ownership check: stopping srv1 preserves srv2's agent.json
            srv1 = TestParticleGUI.McpServer(; config_dir = tmp)
            srv2 = TestParticleGUI.McpServer(; config_dir = tmp)
            @test TestParticleGUI.mcp_server_start!(srv1; port = UInt16(0), config_dir = tmp)
            @test TestParticleGUI.mcp_server_start!(srv2; port = UInt16(0), config_dir = tmp)
            @test srv1.port != srv2.port
            TestParticleGUI.mcp_server_stop!(srv1)
            @test isfile(dfile)
            ok_own, p_own, _ = TestParticleGUI._read_live_agent_discovery(tmp)
            @test ok_own && p_own == srv2.port
            TestParticleGUI.mcp_server_stop!(srv2)
            @test !isfile(dfile)

            # Unreachable discovery fallback to headless AppState
            headless_box2 = AppState[]
            emit2, resp2 = TestParticleGUI._process_stdio_line!(
                "{\"jsonrpc\":\"2.0\",\"id\":11,\"method\":\"ping\"}",
                headless_box2,
                tmp,
            )
            @test emit2 && occursin("\"id\":11", resp2)
            @test length(headless_box2) == 1
        end
    end

    @testset "Strata 1.7 themes, density, viewport, and validation" begin
        atlas = TestParticleGUI._load_gui_atlas()
        ui = UIContext(atlas, InputState())
        app = AppState(; scenario = Int32(1))

        # ThemePresets + ThemeTokens sync
        elev_colors = ColorRGBA[]
        for tp in Int32(1):Int32(4)
            app.theme_preset = tp
            TestParticleGUI._sync_ui_theme_and_density!(ui, app)
            @test ui.theme == TestParticleGUI._resolve_base_theme(tp)
            push!(elev_colors, ui.tokens.surface_elevated)
        end
        # Light and Dark tokens must differ (fixes direct ui.theme assignment desync)
        @test elev_colors[1] != elev_colors[2]

        # Density presets
        for (idx, exp_den) in (
                (Int32(1), DENSITY_COMPACT),
                (Int32(2), DENSITY_STANDARD),
                (Int32(3), DENSITY_COMFORTABLE),
            )
            app.ui_density = idx
            TestParticleGUI._sync_ui_theme_and_density!(ui, app)
            @test ui.tokens.density == exp_den
        end

        # CLI theme & density parsing
        opts = TestParticleGUI._parse_cli_args(
            ["--theme=starship", "--density=comfortable"],
        )
        @test opts.theme_preset == TestParticleGUI.THEME_STARSHIP
        @test opts.ui_density == Int32(3)
        opts_l = TestParticleGUI._parse_cli_args(["--light"])
        @test opts_l.theme_preset == TestParticleGUI.THEME_LIGHT

        # Zoom shortcuts
        inp_z = InputState()
        inp_z.key_mod = MOD_CTRL
        inp_z.last_key = KEY_PLUS
        app.ui_scale = 1.0f0
        @test TestParticleGUI._apply_zoom_shortcut!(app, inp_z)
        @test app.ui_scale ≈ 1.1f0
        inp_z.last_key = KEY_MINUS
        @test TestParticleGUI._apply_zoom_shortcut!(app, inp_z)
        @test app.ui_scale ≈ 1.0f0
        app.ui_scale = 1.95f0
        inp_z.last_key = KEY_PLUS
        @test TestParticleGUI._apply_zoom_shortcut!(app, inp_z)
        @test app.ui_scale == 2.0f0
        inp_z.last_key = KEY_0
        @test TestParticleGUI._apply_zoom_shortcut!(app, inp_z)
        @test app.ui_scale == 1.0f0

        # Smart idle-wait
        app_w = AppState(; scenario = Int32(1))
        app_w.dirty = false
        app_w.playing = false
        ui_w = UIContext(atlas, InputState())
        @test TestParticleGUI._interactive_wait_ms(app_w, ui_w, true) == Int32(0)
        @test TestParticleGUI._interactive_wait_ms(app_w, ui_w, false) == Int32(50)
        app_w.playing = true
        @test TestParticleGUI._interactive_wait_ms(app_w, ui_w, false) == Int32(0)
        app_w.playing = false
        app_w.dirty = true
        @test TestParticleGUI._interactive_wait_ms(app_w, ui_w, false) == Int32(0)
        app_w.dirty = false
        app_w.mcp.active = true
        @test TestParticleGUI._interactive_wait_ms(app_w, ui_w, false) == Int32(16)
        app_w.mcp.active = false

        # Precomputed _ViewportProj matches project_point
        cam = TestParticleGUI.Camera3D()
        r = Rect(10.0f0, 20.0f0, 640.0f0, 480.0f0)
        bmin = Vec3(-2.0, -3.0, -1.5)
        bmax = Vec3(4.0, 1.0, 2.5)
        proj = TestParticleGUI._make_viewport_proj(cam, bmin, bmax, r)
        for pt in (
                (0.0, 0.0, 0.0),
                (1.5, -1.2, 0.7),
                (-1.8, 0.9, 2.2),
            )
            a = TestParticleGUI._project_point(proj, pt[1], pt[2], pt[3])
            b = TestParticleGUI.project_point(
                cam, proj.center, proj.inv_span, r, pt[1], pt[2], pt[3],
            )
            @test a[1] ≈ b[1] atol = 1.0f-4
            @test a[2] ≈ b[2] atol = 1.0f-4
            @test a[3] ≈ b[3] atol = 1.0f-5
        end

        # Cached bmag_min / bmag_max match extrema(data.bmag)
        for sc in Int32(1):Int32(4)
            d = AppState(; scenario = sc).data
            @test !isempty(d.bmag)
            bmin_e, bmax_e = extrema(d.bmag)
            @test d.bmag_min == bmin_e
            @test d.bmag_max == bmax_e
        end

        # Inline validation helpers
        sc_v = SolverConfig()
        sc_v.use_dt_bounds = true
        sc_v.dt_min = 1.0e-3
        sc_v.dt_max = 1.0e-2
        @test isempty(TestParticleGUI._solver_dt_bounds_err(sc_v))
        sc_v.dt_min = 0.1
        @test !isempty(TestParticleGUI._solver_dt_bounds_err(sc_v))

        sc_v.stop_ek_min = true
        sc_v.stop_ek_max = true
        sc_v.ek_min_ev = 10.0
        sc_v.ek_max_ev = 100.0
        @test isempty(TestParticleGUI._solver_ek_bounds_err(sc_v))
        sc_v.ek_min_ev = 100.0
        @test !isempty(TestParticleGUI._solver_ek_bounds_err(sc_v))

        bc_v = BoundaryConfig()
        bc_v.kind = Int32(TestParticleGUI.BC_ABSORBING_BOX)
        @test isempty(TestParticleGUI._boundary_validation_err(bc_v))
        bc_v.lo = Vec3(5.0, -4.0, -4.0)
        @test !isempty(TestParticleGUI._boundary_validation_err(bc_v))
        bc_v.kind = Int32(TestParticleGUI.BC_ABSORBING_SHELL)
        bc_v.r_min = 2.0
        bc_v.r_max = 1.0
        @test !isempty(TestParticleGUI._boundary_validation_err(bc_v))

        app_b = AppState(; scenario = Int32(1))
        app_b.batch_param = Int32(TestParticleGUI.BATCH_ENERGY)
        app_b.batch_log = true
        app_b.batch_min = 10.0
        app_b.batch_max = 100.0
        @test isempty(TestParticleGUI._batch_validation_err(app_b))
        app_b.batch_min = 0.0
        @test !isempty(TestParticleGUI._batch_validation_err(app_b))

        # MCP set_view theme & density + screenshot & plot_png export
        mktempdir() do tmp
            for tp in Int32(1):Int32(4)
                p = joinpath(tmp, "theme_" * string(tp) * ".png")
                @test render_screenshot(
                    p; scenario = Int32(1), theme_preset = tp, sidebar_tab = Int32(4),
                )
                @test isfile(p) && filesize(p) > 1000
            end

            is_err, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_view",
                TestParticleGUI.j_obj(
                    "theme" => TestParticleGUI.j_str("Starship"),
                    "density" => TestParticleGUI.j_str("Standard"),
                    "plot_mode" => TestParticleGUI.j_str("Energy(t)"),
                ),
            )
            @test !is_err
            @test app.theme_preset == TestParticleGUI.THEME_STARSHIP
            @test app.ui_density == Int32(2)

            state_j = TestParticleGUI._state_summary_json(app)
            disp_j = TestParticleGUI.j_get(state_j, "display")
            @test TestParticleGUI.j_str_field(disp_j, "theme", "") == "Starship"
            @test TestParticleGUI.j_str_field(disp_j, "density", "") == "Standard"

            plot_out = joinpath(tmp, "starship_plot.png")
            p_err, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "export_outputs",
                TestParticleGUI.j_obj(
                    "kind" => TestParticleGUI.j_str("plot_png"),
                    "path" => TestParticleGUI.j_str(plot_out),
                ),
            )
            @test !p_err && isfile(plot_out) && filesize(plot_out) > 1000

            bad_err, _ = TestParticleGUI.dispatch_agent_tool!(
                app,
                "set_view",
                TestParticleGUI.j_obj("theme" => TestParticleGUI.j_str("Nonexistent")),
            )
            @test bad_err
            @test app.theme_preset == TestParticleGUI.THEME_STARSHIP
        end
    end

    @testset "Strata 1.7 Tier 2: RichTable, responsive layout, and baked atlas" begin
        mktempdir() do tmp
            # Baked SDF font atlas roundtrip + Unicode fallback + error handling
            strata_dir = pkgdir(Strata)
            reg_ttf = joinpath(strata_dir, "assets", "fonts", "DejaVuSans.ttf")
            mono_ttf = joinpath(strata_dir, "assets", "fonts", "DejaVuSansMono.ttf")
            @test isfile(reg_ttf)
            meta, pixels = Strata.bake_atlas(
                reg_ttf, 40, TestParticleGUI.PHYSICS_EXTRA_CHARSET;
                atlas_size = 1536,
                mono_path = isfile(mono_ttf) ? mono_ttf : "",
                bold_path = "",
                fallback_path = reg_ttf,
            )
            tpfa = joinpath(tmp, TestParticleGUI.BAKED_ATLAS_FILENAME)
            @test write_baked_atlas(tpfa, meta, pixels) == tpfa
            @test filesize(tpfa) > 1000
            baked = read_baked_atlas(tpfa)
            @test baked.loaded
            @test baked.width == meta.width
            @test baked.height == meta.height
            @test baked.mono_loaded == meta.mono_loaded
            @test glyph_metric(baked, UInt32('₀')).valid
            @test glyph_metric(baked, UInt32('°')).valid
            @test glyph_metric(baked, UInt32('Δ')).valid

            # Missing & corrupted files fail closed to empty_sdf_atlas()
            @test !read_baked_atlas(joinpath(tmp, "missing.tpfa")).loaded
            bad_tpfa = joinpath(tmp, "bad.tpfa")
            write(bad_tpfa, UInt8[0x01, 0x02, 0x03, 0x04])
            @test !read_baked_atlas(bad_tpfa).loaded

            # Font-load failure falls back to empty_sdf_atlas() without throwing
            fb_missing = TestParticleGUI._safe_load_sdf_font(
                joinpath(tmp, "missing.ttf"), "", "",
            )
            @test fb_missing isa SDFFontAtlas && !fb_missing.loaded
            bad_ttf = joinpath(tmp, "bad.ttf")
            write(bad_ttf, UInt8[0x01, 0x02, 0x03, 0x04])
            fb_corrupt = TestParticleGUI._safe_load_sdf_font(bad_ttf, "", "")
            @test fb_corrupt isa SDFFontAtlas && !fb_corrupt.loaded

            # Render full screenshot using baked atlas without FreeType
            app_b = AppState(; scenario = Int32(1), plot_mode = Int32(5))
            shot_baked = joinpath(tmp, "baked_ensemble.png")
            @test TestParticleGUI._render_app_to_png!(
                app_b, shot_baked; width = 1280, height = 800, atlas = baked,
            )
            @test isfile(shot_baked) && filesize(shot_baked) > 1000

            # Ensemble RichTable groups, rows, selection sync, and disabled group
            app_e = AppState(; scenario = Int32(2), setup_mode = Int32(2))
            base_p = ParticleSpec()
            batch = generate_particle_batch(
                base_p, Int32(TestParticleGUI.BATCH_PITCH), 4, 20.0, 80.0,
            )
            batch[3].enabled = false
            app_e.particles = batch
            app_e.selected_particle = Int32(2)
            TestParticleGUI._rebuild_particle_ui_cache!(app_e)
            TestParticleGUI.refresh_simulation!(app_e)

            tbl = app_e.ensemble_table
            @test length(tbl.columns) == 7
            @test tbl.sticky_columns == 1
            # 1 traced group + 3 traced rows + 1 disabled group + 1 disabled row = 6
            @test length(tbl.rows) == 6
            @test tbl.rows[1].group == "Traced Particles"
            @test tbl.rows[5].group == "Disabled Particles"
            @test app_e.ensemble_row_pids == Int32[0, 1, 2, 4, 0, 3]
            @test table_is_row_selected(tbl.state, 3)

            # Switch to Ensemble via MCP set_view & verify plot_png rejects cleanly
            is_err, _ = TestParticleGUI.dispatch_agent_tool!(
                app_e,
                "set_view",
                TestParticleGUI.j_obj("plot_mode" => TestParticleGUI.j_str("Ensemble")),
            )
            @test !is_err && app_e.plot_mode == Int32(5)
            p_err, _ = TestParticleGUI.dispatch_agent_tool!(
                app_e,
                "export_outputs",
                TestParticleGUI.j_obj(
                    "kind" => TestParticleGUI.j_str("plot_png"),
                    "path" => TestParticleGUI.j_str(joinpath(tmp, "ens.png")),
                ),
            )
            @test p_err

            ens_csv = joinpath(tmp, "ens.csv")
            c_err, c_msg = TestParticleGUI.dispatch_agent_tool!(
                app_e,
                "export_outputs",
                TestParticleGUI.j_obj(
                    "kind" => TestParticleGUI.j_str("plot_csv"),
                    "path" => TestParticleGUI.j_str(ens_csv),
                ),
            )
            @test c_err &&
                occursin("Ensemble", TestParticleGUI.json_string(c_msg)) &&
                !isfile(ens_csv)

            # Steady-frame allocation gate on Ensemble RichTable & narrow 820x640 reflow
            ui_e = UIContext(baked, InputState())
            list_e = DrawList(65536)
            metrics_e = AppMetrics()
            metrics_e.fps = 60.0f0
            for _ in 1:5
                TestParticleGUI.render_app!(
                    list_e, app_e, ui_e, 1280.0f0, 800.0f0, metrics_e,
                )
            end
            alloc_ens = @allocated TestParticleGUI.render_app!(
                list_e, app_e, ui_e, 1280.0f0, 800.0f0, metrics_e,
            )
            @test alloc_ens <= 256

            for _ in 1:5
                TestParticleGUI.render_app!(
                    list_e, app_e, ui_e, 820.0f0, 640.0f0, metrics_e,
                )
            end
            alloc_narrow = @allocated TestParticleGUI.render_app!(
                list_e, app_e, ui_e, 820.0f0, 640.0f0, metrics_e,
            )
            @test alloc_narrow <= 256

            # Idle Ensemble frame must not overwrite sidebar Add/Dup selection
            push!(app_e.particles, ParticleSpec())
            new_pid = Int32(length(app_e.particles))
            app_e.selected_particle = new_pid
            @test table_is_row_selected(app_e.ensemble_table.state, 3)
            TestParticleGUI.render_app!(
                list_e, app_e, ui_e, 1280.0f0, 800.0f0, metrics_e,
            )
            @test app_e.selected_particle == new_pid
            pop!(app_e.particles)
            app_e.selected_particle = Int32(2)
            TestParticleGUI._rebuild_particle_ui_cache!(app_e)
            TestParticleGUI.refresh_simulation!(app_e)

            # Responsive narrow & wide screenshots across modes
            for (fname, w, h, pm) in (
                    ("wide_ens.png", 1280, 800, Int32(5)),
                    ("narrow_ens.png", 820, 640, Int32(5)),
                    ("narrow_slice.png", 820, 640, Int32(4)),
                )
                app_e.plot_mode = pm
                app_e.slice_dirty = true
                outp = joinpath(tmp, fname)
                @test TestParticleGUI._render_app_to_png!(
                    app_e, outp; width = w, height = h, atlas = baked,
                )
                @test isfile(outp) && filesize(outp) > 1000
            end
        end
    end

    @testset "Escape key behavior" begin
        inp = InputState()
        inp.quit = true
        inp.last_key = KEY_ESCAPE
        inp.close_requested = false
        TestParticleGUI._suppress_escape_quit!(inp, false)
        @test !inp.quit
        @test inp.last_key == KEY_ESCAPE

        # Real OS quit (quit_all=true) and window close button remain honored
        inp_quit = InputState()
        inp_quit.quit = true
        inp_quit.last_key = KEY_ESCAPE
        TestParticleGUI._suppress_escape_quit!(inp_quit, true)
        @test inp_quit.quit

        inp_close = InputState()
        inp_close.quit = true
        inp_close.close_requested = true
        inp_close.last_key = KEY_ESCAPE
        TestParticleGUI._suppress_escape_quit!(inp_close, false)
        @test inp_close.quit

        # Pressing Esc closes the Agent modal without exiting
        atlas = TestParticleGUI._load_gui_atlas()
        inp_modal = InputState()
        inp_modal.quit = true
        inp_modal.last_key = KEY_ESCAPE
        TestParticleGUI._suppress_escape_quit!(inp_modal, false)
        @test !inp_modal.quit
        ui = UIContext(atlas, inp_modal)
        list = DrawList(65536)
        app = AppState(; scenario = Int32(1))
        app.agent_modal_open = true
        metrics = AppMetrics(); metrics.fps = 60.0f0
        TestParticleGUI.render_app!(list, app, ui, 960.0f0, 600.0f0, metrics)
        @test !app.agent_modal_open
        @test !inp_modal.quit
    end

    @testset "Aqua" begin
        Aqua.test_all(TestParticleGUI)
    end

    @testset "Package hygiene" begin
        pkg_root = pkgdir(TestParticleGUI)
        @test pkg_root !== nothing

        license_path = joinpath(pkg_root, "LICENSE")
        @test isfile(license_path)
        @test occursin("MIT License", read(license_path, String))

        readme_path = joinpath(pkg_root, "README.md")
        @test isfile(readme_path)
        @test filesize(readme_path) > 100

        @test isfile(joinpath(pkg_root, "assets", "icon.png"))
        @test isfile(joinpath(pkg_root, "assets", "icon.ico"))

        @test !isfile(joinpath(pkg_root, "LocalPreferences.toml"))

        proj = TOML.parsefile(joinpath(pkg_root, "Project.toml"))
        @test proj["name"] == "TestParticleGUI"
        @test !isempty(proj["uuid"])
        @test !isempty(proj["version"])
        @test TestParticleGUI.MCP_SERVER_VERSION == proj["version"]
        @test !isempty(proj["authors"])
        @test haskey(proj, "apps") && haskey(proj["apps"], "testparticle-gui")

        deps = proj["deps"]
        compat = proj["compat"]
        @test haskey(compat, "julia")
        @test haskey(deps, "BorisPushersCore")
        @test !haskey(deps, "SciMLBase")
        for dep in keys(deps)
            @test haskey(compat, dep)
        end

        @test all(n -> isdefined(TestParticleGUI, n), names(TestParticleGUI))
        @test isdefined(TestParticleGUI, :main)

        src_dir = joinpath(pkg_root, "src")
        for fn in readdir(src_dir)
            endswith(fn, ".jl") || continue
            src = read(joinpath(src_dir, fn), String)
            @test !occursin("eval(", src)
            @test !occursin("@eval", src)
        end
    end

    @testset "Performance" begin
        r = Vec3(1.0, 2.0, 3.0)
        for sc in Int32(1):Int32(4)
            fm = preset_field_bundle(sc, SimParams(; scenario = sc))
            @test _check_eval_alloc(fm, r, 0.0) == 0
        end

        fm_vm = compile_analytical_fields("Bz = 1.0e-8 * (1.0 + 0.1 * x); Ex = 0.5 * t")
        @test isempty(fm_vm.error_msg)
        @test _check_eval_alloc(fm_vm, r, 1.0) == 0

        mktempdir() do tmp
            vtk_path = joinpath(tmp, "sample.vtk")
            write_sample_field(vtk_path)
            for order in (1, 3)
                fm_vtk = load_field_file(vtk_path; order = order)
                @test isempty(fm_vtk.error_msg)
                @test _check_eval_alloc(fm_vtk, Vec3(0.3, -0.4, 0.5), 0.0) == 0
            end
        end

        atlas = TestParticleGUI._load_gui_atlas()
        ui = UIContext(atlas, InputState())
        list = DrawList(65536)
        app = AppState(; scenario = Int32(1))
        metrics = AppMetrics()
        metrics.fps = 60.0f0
        for tp in Int32(1):Int32(4)
            app.theme_preset = tp
            @test _bench_steady_frame!(list, app, ui, metrics) <= 256
        end
        app.theme_preset = TestParticleGUI.THEME_DARK
        for tab in Int32(1):Int32(4)
            app.sidebar_tab = tab
            @test _bench_steady_frame!(list, app, ui, metrics) <= 256
        end
        app_rel = AppState(; scenario = Int32(2), setup_mode = Int32(2))
        app_rel.custom.relativistic = false
        for sv in (
                Int32(TestParticleGUI.SOLVER_VAY),
                Int32(TestParticleGUI.SOLVER_HIGUERA_CARY),
            )
            app_rel.params.solver = sv
            TestParticleGUI._rebuild_solver_summary!(app_rel)
            for tab in (Int32(1), Int32(2))
                app_rel.sidebar_tab = tab
                @test _bench_steady_frame!(list, app_rel, ui, metrics) <= 256
            end
        end
        app.sidebar_tab = Int32(1)

        mktempdir() do tmp
            app.mcp.config_dir = tmp
            @test TestParticleGUI.mcp_server_start!(
                app.mcp; port = UInt16(0), config_dir = tmp,
            )
            try
                for _ in 1:5
                    TestParticleGUI.mcp_server_poll!(app.mcp, app)
                end
                poll_alloc = @allocated TestParticleGUI.mcp_server_poll!(app.mcp, app)
                @test poll_alloc == 0
                @test _bench_steady_frame!(list, app, ui, metrics) <= 256
            finally
                TestParticleGUI.mcp_server_stop!(app.mcp)
            end
        end

        for sc in Int32(1):Int32(4)
            npts, sim_alloc, elapsed_s = _bench_simulation(sc)
            @test npts > 10
            @test sim_alloc <= 256 * 1024
            @test elapsed_s < 2.0
        end
    end
end
