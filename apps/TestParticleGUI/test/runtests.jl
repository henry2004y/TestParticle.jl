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
        @test !isempty(proj["authors"])
        @test haskey(proj, "apps") && haskey(proj["apps"], "testparticle-gui")

        deps = proj["deps"]
        compat = proj["compat"]
        @test haskey(compat, "julia")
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
        @test _bench_steady_frame!(list, app, ui, metrics) <= 256

        for sc in Int32(1):Int32(4)
            npts, sim_alloc, elapsed_s = _bench_simulation(sc)
            @test npts > 10
            @test sim_alloc <= 256 * 1024
            @test elapsed_s < 2.0
        end
    end
end
