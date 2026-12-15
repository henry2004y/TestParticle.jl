using Test
using TestParticleGUI

@testset "TestParticleGUI" begin
    @testset "Headless run and screenshot" begin
        @test run_gui(; args = ["--cpu", "--headless", "--frames=3"]) == Cint(0)

        mktempdir() do tmp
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
            @test write_vtk(vtk_path, xs, ys, zs, bx, by, bz; ex = ex, ey = ey, ez = ez) ==
                vtk_path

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
                println(io, "<VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">")
                println(io, "  <ImageData WholeExtent=\"0 1 0 1 0 1\" Origin=\"-1 -1 -1\" Spacing=\"2 2 2\">")
                println(io, "    <Piece Extent=\"0 1 0 1 0 1\">")
                println(io, "      <PointData>")
                println(io, "        <DataArray type=\"Float64\" Name=\"B\" NumberOfComponents=\"3\" format=\"ascii\">")
                for _ in 1:8
                    println(io, "          0.0 0.0 1.5")
                end
                println(io, "        </DataArray>")
                println(io, "        <DataArray type=\"Float64\" Name=\"E\" NumberOfComponents=\"3\" format=\"ascii\">")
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
end
