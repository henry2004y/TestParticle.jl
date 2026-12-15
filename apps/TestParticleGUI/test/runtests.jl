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
            ve, vb = eval_eb!(vfm, Vec3(0.0, 0.0, 0.0), 0.0)
            @test ve.x ≈ 0.25
            @test ve.y ≈ -0.5
            @test ve.z ≈ 0.0
            @test vb.x ≈ 0.0
            @test vb.y ≈ 0.0
            @test vb.z ≈ 1.5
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
