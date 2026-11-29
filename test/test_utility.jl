module test_utility

# Load the shared fixtures into Main so that `using ..test_common` resolves even
# when this file is run on its own.
if !isdefined(Main, :test_common)
    Base.include(Main, joinpath(@__DIR__, "test_common.jl"))
end

using Test
using TestParticle
using TestParticle: ClampExtrap, FillExtrap, LazyTimeInterpolator, WrapExtrap,
    generate_sphere, get_adiabaticity, get_curvature_radius, get_first_crossing,
    get_gyroperiod, get_gyroradius, get_mean_magnitude, get_particle_crossings,
    get_particle_flux
using TestParticle: cart2sph, cart2sphvec, PeriodicBC, sph2cartvec, StorePolicy, ZeroField
using StaticArrays
using LinearAlgebra
using OrdinaryDiffEq
using Random
using Unitful
import TestParticle as TP
using Meshes: Vec, Plane, Disk, Point, Sphere, CartesianGrid, RectilinearGrid, StructuredGrid
using SciMLBase
using ..test_common: uniform_grid, cartesian_grid

"""
    MockSol(t, u)

Linear interpolant over `(t, u)` standing in for an `ODESolution`, which is all
the detector and flux helpers read from a solution.
"""
struct MockSol{T, U}
    t::T
    u::U
end
(s::MockSol)(t) = begin
    i = searchsortedlast(s.t, t)
    if i == 0
        return s.u[1]
    elseif i == length(s.t)
        return s.u[end]
    end
    f = (t - s.t[i]) / (s.t[i + 1] - s.t[i])
    return s.u[i] .+ f .* (s.u[i + 1] .- s.u[i])
end

struct _TestFieldLoader
    scale::Float64
end
(l::_TestFieldLoader)(i::Int) = x -> SA[l.scale * i * x[1], l.scale * i * x[2], x[3]]

function interpolation_construction_allocations(B, x, order, store)
    build_interpolator(B, x, x, x, order; store)
    GC.gc()
    return @allocated build_interpolator(B, x, x, x, order; store)
end

@testset "Diagnostics follow the model" begin
    B_z(x) = SA[0.0, 0.0, 1.0e-8]
    v = [0.0, 1.0e5, 1.0e4]
    u0 = [0.0, 0.0, 0.0, v...]
    tspan = (0.0, 1.0e-9)
    electron = prepare(; species = Electron, B = B_z)
    energy = Electron.m * sum(abs2, v) / (2 * Proton.q)
    sol = solve(TraceProblem(u0, tspan, electron), Tsit5())
    @test TP.get_energy(sol)[1] ≈ energy
    @test TP.get_velocity(sol)[:, 1] ≈ v

    γv = [0.0, 0.0, 0.0, 2 * TP.c, 0.0, 0.0]
    rel = TraceProblem{RelativisticOrbit}(γv, tspan, electron)
    @test remake(rel; u0 = SVector{6}(γv)) isa TraceProblem{RelativisticOrbit}
    sol_rel = solve(rel, Tsit5(); dt = 1.0e-10)
    @test TP.get_velocity(sol_rel)[1, 1] ≈ 2 * TP.c / √5
    @test TP.get_energy(sol_rel)[1] ≈ (√5 - 1) * Electron.m * TP.c^2 / Proton.q

    p_f32 = prepare(; B = B_z, c = TP.c)
    u0_f32 = SA[0.0f0, 0.0f0, 0.0f0, 1.0f4, 0.0f0, 0.0f0]
    sol_f32 = solve(
        TraceProblem{RelativisticOrbit}(u0_f32, (0.0f0, 1.0f-9), p_f32), Tsit5()
    )
    @test TP.get_energy(sol_f32)[1] ≈ Float32(1.0e8 / (2 * (Proton.q / Proton.m)))

    # The default equations imply the model, and an explicit one must agree with them.
    @test TraceProblem(trace_relativistic!, γv, tspan, electron) isa
        TraceProblem{RelativisticOrbit}
    p_gc = prepare(; species = Electron, B = B_z)
    @test TP.get_energy(solve(TraceProblem(trace_gc!, u0, tspan, p_gc), Tsit5()))[1] ≈ energy
    @test_throws ArgumentError TraceProblem{RelativisticOrbit}(trace!, γv, tspan, electron)
    @test remake(rel; f = trace!) isa TraceProblem{FullOrbit}

    # Without a velocity part, these must not read the canonical momentum as one.
    p_can = prepare_canonical(; A = x -> SA[0.0, 0.0, 0.0])
    sol_can = solve(TraceCanonicalProblem(SVector{6}(u0), (0.0, 1.0), p_can), Tsit5())
    @test_throws MethodError TP.get_energy(sol_can)
    @test_throws MethodError TP.get_velocity(sol_can)

    # The state alone cannot tell `γv` from `v`.
    B_g(x) = SA[0.0, 1.0e-8 * x[3] / 1.0e6, 1.0e-8]
    E_g(x) = SA[0.0, -0.5 * TP.c * 1.0e-8, 0.0]
    p_g = prepare(; species = Electron, E = E_g, B = B_g)
    xv_rel = SVector{6}(γv) + SA[0.0, 0.0, 1.0e5, 0.0, 0.0, 0.0]
    @test !isapprox(
        TP.get_adiabaticity(xv_rel, p_g, 0.0; model = RelativisticOrbit()),
        TP.get_adiabaticity(xv_rel, p_g, 0.0);
        rtol = 0.1
    )

    # Drifting at `v_E` is no gyration.
    E_x(x) = SA[1.0e-3, 0.0, 0.0]
    p_E = prepare(; E = E_x, B = B_g)
    r = SA[0.0, 0.0, 1.0e5]
    v_E = TP._get_exb_drift(E_x(r), B_g(r), norm(B_g(r)))
    @test TP.get_adiabaticity(vcat(r, v_E), p_E, 0.0) ≈ 0 atol = 1.0e-10

    # A particle at a current-sheet null is not adiabatic, wherever its guiding center lands.
    B_sheet(x) = SA[2.0e-8 * tanh(x[3] / 1.0e6), 0.0, 1.0e-10]
    p_sheet = prepare(; B = B_sheet)
    @test TP.get_adiabaticity(SA[0.0, 0.0, 2.0e3, 0.0, 3.0e5, 0.0], p_sheet, 0.0) > 1
end

@testset "Utility" begin
    @testset "Basic Utility" begin
        V, B = 440.0e3, 5.0e-9
        r = get_gyroradius(V, B)
        @test r ≈ 918692.2725070775
        @test get_gyroperiod(B) ≈ 13.118894973717941
    end

    @testset "Mean Magnitude" begin
        # Test for get_mean_magnitude
        # 1D
        B1 = [1.0, 2.0, 3.0]
        @test get_mean_magnitude(B1) ≈ 3.7416573867739413

        # 3D vector field
        nx, ny, nz = 2, 2, 2
        B = zeros(3, nx, ny, nz)
        B[1, :, :, :] .= 1.0
        B[2, :, :, :] .= 2.0
        B[3, :, :, :] .= 2.0
        # Magnitude of each vector is sqrt(1^2 + 2^2 + 2^2) = sqrt(9) = 3
        # RMS should be 3.0
        @test get_mean_magnitude(B) ≈ 3.0

        # Verify against manual calculation for a varying field
        B2 = zeros(3, 2)
        B2[:, 1] = [1.0, 0.0, 0.0]
        B2[:, 2] = [0.0, 3.0, 4.0] # mag 5
        # RMS = sqrt((1^2 + 5^2)/2) = sqrt(26/2) = sqrt(13) ≈ 3.60555
        @test get_mean_magnitude(B2) ≈ sqrt(13)
    end

    @testset "Sphere Generation" begin
        r = 2.0
        nθ, nϕ = 4, 8
        x, y, z = generate_sphere(nθ, nϕ, r)
        @test size(x) == size(y) == size(z) == (nϕ, nθ) && all(hypot.(x, y, z) .≈ r)
    end

    @testset "Coordinate Vector Transformation" begin
        # Test sph2cartvec
        # On x-axis: (1, 0, 0) -> theta=pi/2, phi=0
        # er = (1, 0, 0), etheta = (0, 0, -1), ephi = (0, 1, 0)
        @test sph2cartvec(1, 0, 0, π / 2, 0) ≈ [1, 0, 0]
        @test sph2cartvec(0, 1, 0, π / 2, 0) ≈ [0, 0, -1]
        @test sph2cartvec(0, 0, 1, π / 2, 0) ≈ [0, 1, 0]

        # Test cart2sphvec
        @test cart2sphvec(1, 0, 0, 1, 0, 0) ≈ [1, 0, 0]
        @test cart2sphvec(0, 0, -1, 1, 0, 0) ≈ [0, 1, 0]
        @test cart2sphvec(0, 1, 0, 1, 0, 0) ≈ [0, 0, 1]

        # Test z-axis (rho=0)
        @test cart2sphvec(1, 0, 0, 0, 0, 1) ≈ [0, 1, 0] # theta=0, phi=0
        @test cart2sphvec(0, 1, 0, 0, 0, 1) ≈ [0, 0, 1]
        @test cart2sphvec(0, 0, 1, 0, 0, 1) ≈ [1, 0, 0]

        # Inverses
        x, y, z = 1.2, 3.4, 5.6
        vx, vy, vz = 0.1, 0.2, 0.3
        vr, vθ, vϕ = cart2sphvec(vx, vy, vz, x, y, z)
        r, θ, ϕ = cart2sph(x, y, z)
        vx2, vy2, vz2 = sph2cartvec(vr, vθ, vϕ, θ, ϕ)
        @test [vx, vy, vz] ≈ [vx2, vy2, vz2]
    end

    @testset "Interpolation" begin
        # From runtests.jl
        begin # scalar interpolation
            x = range(-10, 10, length = 4)
            y = range(-10, 10, length = 6)
            z = range(-10, 10, length = 8)
            n = [
                Float32(i + j + k)
                    for i in eachindex(x), j in eachindex(y), k in eachindex(z)
            ]
            nfunc01 = build_interpolator(n, x, y, z, 0)
            @test nfunc01(SA[-10, -10, -10]) ≈ 3.0
            nfunc11 = build_interpolator(n, x, y, z)
            @test nfunc11(SA[9, 0, 0]) ≈ 11.85
            # bc=PeriodicBC(endpoint=:exclusive) (previously WrapExtrap())
            nfunc12 = build_interpolator(n, x, y, z, 1, PeriodicBC(endpoint = :exclusive))
            @test nfunc12(SA[20, 0, 0]) ≈ 9.5
            # bc=ClampExtrap() (previously bc=3)
            nfunc13 = build_interpolator(n, x, y, z, 1, ClampExtrap())
            @test nfunc13(SA[20, 0, 0]) ≈ 12.0

            nfunc31 = build_interpolator(n, x, y, z, 3)
            @test nfunc31(SA[9, 0, 0]) ≈ 11.85
            # bc=PeriodicBC(endpoint=:exclusive) (previously WrapExtrap())
            nfunc32 = build_interpolator(n, x, y, z, 3, PeriodicBC(endpoint = :exclusive))
            @test nfunc32(SA[20, 0, 0]) ≈ 9.25
            # bc=ClampExtrap() (previously bc=3)
            nfunc33 = build_interpolator(n, x, y, z, 3, ClampExtrap())
            @test nfunc33(SA[20, 0, 0]) ≈ 12.0
        end

        begin # spherical interpolation
            r = range(0.1, 10, length = 11)
            θ = range(0, π, length = 11)
            ϕ = range(0, 2π, length = 11)
            # Vector field
            B = fill(0.0, 3, length(r), length(θ), length(ϕ))
            B[1, :, :, :] .= 1.0
            Bfunc = build_interpolator(StructuredGrid, B, r, θ, ϕ)
            @test Bfunc(SA[1, 1, 1]) ≈ [0.57735, 0.57735, 0.57735] atol = 1.0e-5
            # Scalar field
            A = ones(length(r), length(θ), length(ϕ))
            Afunc = build_interpolator(StructuredGrid, A, r, θ, ϕ)
            @test Afunc(SA[1, 1, 1]) == 1.0
            @test isnan(Afunc(SA[0, 0, 0]))

            Bfunc3 = build_interpolator(StructuredGrid, B, r, θ, ϕ, 3)
            @test Bfunc3(SA[1, 1, 1]) ≈ [0.57735, 0.57735, 0.57735] atol = 1.0e-5
            Afunc3 = build_interpolator(StructuredGrid, A, r, θ, ϕ, 3)
            @test Afunc3(SA[1, 1, 1]) ≈ 1.0

            # Constant interpolation (order=0)
            Bfunc0 = build_interpolator(StructuredGrid, B, r, θ, ϕ, 0)
            @test Bfunc0(SA[1, 1, 1]) ≈ [0.57735, 0.57735, 0.57735] atol = 1.0e-5
            Afunc0 = build_interpolator(StructuredGrid, A, r, θ, ϕ, 0)
            @test Afunc0(SA[1, 1, 1]) == 1.0
        end

        begin # non-uniform spherical interpolation
            r = logrange(1.0, 10.0, length = 11)
            θ = range(0, π, length = 11)
            ϕ = range(0, 2π, length = 11)
            # Vector field
            B = fill(0.0, 3, length(r), length(θ), length(ϕ))
            B[1, :, :, :] .= 1.0
            Bfunc = build_interpolator(StructuredGrid, B, r, θ, ϕ)
            @test Bfunc(SA[1, 1, 1]) ≈ [0.57735, 0.57735, 0.57735] atol = 1.0e-5
            # Scalar field
            A = ones(length(r), length(θ), length(ϕ))
            Afunc = build_interpolator(StructuredGrid, A, r, θ, ϕ)
            @test Afunc(SA[1, 1, 1]) == 1.0
            @test isnan(Afunc(SA[0, 0, 0]))
        end

        @testset "Time-independent call with time argument" begin
            # 3D
            x = y = z = range(0, 10, length = 5)
            B = rand(3, 5, 5, 5)
            itp3d = build_interpolator(CartesianGrid, B, x, y, z)
            pt = SA[1.0, 2.0, 3.0]
            @test itp3d(pt, 0.0) == itp3d(pt)

            # 2D
            itp2d = build_interpolator(CartesianGrid, B[:, :, :, 1], x, y)
            pt2d = SA[1.0, 2.0]
            @test itp2d(pt2d, 0.0) == itp2d(pt2d)

            # 1D
            itp1d = build_interpolator(CartesianGrid, B[:, :, 1, 1], x)
            pt1d = SA[1.0]
            @test itp1d(pt1d, 0.0) == itp1d(pt1d)

            # Spherical
            r = range(1, 10, length = 5)
            theta = range(0, pi, length = 5)
            phi = range(0, 2pi, length = 5)
            Bsph = rand(3, 5, 5, 5)
            Bsph[:, :, :, end] .= Bsph[:, :, :, 1]
            itpsph = build_interpolator(StructuredGrid, Bsph, r, theta, phi)
            ptsph = SA[1.0, 1.0, 1.0]
            @test itpsph(ptsph, 0.0) == itpsph(ptsph)
        end

        @testset "Mixed precision" begin
            x32 = range(0.0f0, 1.0f0, length = 11)
            # Field in Float32 SVectors
            B32 = [SA[Float32(sin(2π * xi)), 0.0f0, 0.0f0] for xi in x32, yi in x32, zi in x32]
            # Grid in Float64
            x64 = range(0.0, 1.0, length = 11)

            for order in (1, 3)
                itp = build_interpolator(B32, x64, x64, x64, order, FillExtrap(NaN))
                @test itp(SA[0.2, 0.5, 0.5]) ≈ SA[sinpi(0.4), 0.0, 0.0] atol = 1.0e-5
            end

            # Should throw ArgumentError for order=2 (unsupported order)
            @test_throws ArgumentError build_interpolator(B32, x64, x64, x64, 2, FillExtrap(NaN))
        end

        @testset "Storage policy" begin
            n = 32
            x = range(0.0f0, 1.0f0, length = n)
            B = ones(Float32, 3, n, n, n)
            B_svector = fill(SA[1.0f0, 1.0f0, 1.0f0], n, n, n)
            copy_store = StorePolicy()
            reference_store = StorePolicy(copy = false)
            location = SA[0.5f0, 0.5f0, 0.5f0]

            for (field, order) in ((B, 1), (B_svector, 3))
                copy_bytes = interpolation_construction_allocations(
                    field, x, order, copy_store
                )
                reference_bytes = interpolation_construction_allocations(
                    field, x, order, reference_store
                )
                @test copy_bytes >= sizeof(field)
                @test reference_bytes < sizeof(field) ÷ 100

                copied = build_interpolator(
                    field, x, x, x, order; store = copy_store
                )
                referenced = build_interpolator(
                    field, x, x, x, order; store = reference_store
                )
                @test copied(location) ≈ referenced(location)
            end

            fallback = @test_logs (:warn, r"falling back to owned storage") begin
                build_interpolator(B, x, x, x, 3; store = reference_store)
            end
            @test fallback(location) == SA[1.0f0, 1.0f0, 1.0f0]

            copied = build_interpolator(B, x, x, x)
            referenced = build_interpolator(
                B, x, x, x; store = reference_store
            )
            fill!(B, 2.0f0)
            @test copied(location) == SA[1.0f0, 1.0f0, 1.0f0]
            @test referenced(location) == SA[2.0f0, 2.0f0, 2.0f0]
        end
    end

    @testset "SVector Interpolation" begin
        # From test_svector_interp.jl
        # Cartesian Grid
        nx, ny, nz = 10, 10, 10
        gridx = range(0.0, 10.0, length = nx)
        gridy = range(0.0, 10.0, length = ny)
        gridz = range(0.0, 10.0, length = nz)

        # Create random field
        Random.seed!(42)
        B_array = rand(3, nx, ny, nz)
        B_svector = reinterpret(reshape, SVector{3, Float64}, B_array)

        # Interpolator using Array{Float64, 4} (Implicitly converted internally)
        itp_implicit = build_interpolator(CartesianGrid, B_array, gridx, gridy, gridz)

        # Interpolator using Array{SVector, 3} (Explicitly passed)
        itp_explicit = build_interpolator(CartesianGrid, B_svector, gridx, gridy, gridz)

        # Compare
        pt = SA[5.5, 5.5, 5.5]
        @test itp_implicit(pt) ≈ itp_explicit(pt)
        @test itp_explicit(pt) isa SVector{3, Float64}

        # Spherical Grid
        r = range(1.0, 10.0, length = 10)
        theta = range(0.0, π, length = 10)
        phi = range(0.0, 2π, length = 10)

        B_array_sph = rand(3, 10, 10, 10)
        B_array_sph[:, :, :, end] .= B_array_sph[:, :, :, 1]
        B_svector_sph = reinterpret(reshape, SVector{3, Float64}, B_array_sph)

        itp_sph_implicit = build_interpolator(StructuredGrid, B_array_sph, r, theta, phi)
        itp_sph_explicit = build_interpolator(StructuredGrid, B_svector_sph, r, theta, phi)

        pt_cart = SA[5.0, 0.0, 0.0] # On x-axis

        @test itp_sph_implicit(pt_cart) ≈ itp_sph_explicit(pt_cart)
        @test itp_sph_explicit(pt_cart) isa SVector{3, Float64}

        # 2D case
        B_array_2d = rand(3, nx, ny)
        B_svector_2d = reinterpret(reshape, SVector{3, Float64}, B_array_2d)

        itp_2d_implicit = build_interpolator(CartesianGrid, B_array_2d, gridx, gridy)
        itp_2d_explicit = build_interpolator(CartesianGrid, B_svector_2d, gridx, gridy)

        pt_2d = SA[5.5, 5.5]
        @test itp_2d_implicit(pt_2d) ≈ itp_2d_explicit(pt_2d)
    end

    @testset "CartesianNonUniform" begin
        # From test_svector_interp.jl
        x = range(0.0, 10.0, length = 11)
        y = range(0.0, 10.0, length = 11)
        z = range(0.0, 10.0, length = 11)

        # Vector field
        B = fill(0.0, 3, length(x), length(y), length(z))
        B[1, :, :, :] .= 1.0 # Bx = 1.0

        Bfunc = build_interpolator(RectilinearGrid, B, x, y, z)
        @test Bfunc(SA[5.0, 5.0, 5.0]) ≈ [1.0, 0.0, 0.0]

        # Scalar field
        A = fill(2.0, length(x), length(y), length(z))
        Afunc = build_interpolator(RectilinearGrid, A, x, y, z)
        @test Afunc(SA[5.0, 5.0, 5.0]) ≈ 2.0

        # Check interpolation values
        # Linear gradient
        A_grad = [i + j + k for i in x, j in y, k in z]
        Afunc_grad = build_interpolator(RectilinearGrid, A_grad, x, y, z)

        # Center point: 5.0, 5.0, 5.0 -> should match exactly for linear interpolation
        # value = 5.0 + 5.0 + 5.0 = 15.0
        @test Afunc_grad(SA[5.0, 5.0, 5.0]) ≈ 15.0

        # Off-grid point: 5.5, 5.5, 5.5
        # Should be 5.5 + 5.5 + 5.5 = 16.5
        @test Afunc_grad(SA[5.5, 5.5, 5.5]) ≈ 16.5

        # SVector array support
        B_sv = [SA[1.0, 0.0, 0.0] for i in x, j in y, k in z]
        Bfunc_sv = build_interpolator(RectilinearGrid, B_sv, x, y, z)
        @test Bfunc_sv(SA[5.0, 5.0, 5.0]) ≈ SA[1.0, 0.0, 0.0]

        # Non-uniform grid check
        x_nu = [0.0, 1.0, 4.0, 9.0]
        y_nu = [0.0, 1.0, 4.0, 9.0]
        z_nu = [0.0, 1.0, 4.0, 9.0]
        A_nu = [sqrt(i) + sqrt(j) + sqrt(k) for i in x_nu, j in y_nu, k in z_nu]

        # Check if we can interpolate on this
        Afunc_nu = build_interpolator(RectilinearGrid, A_nu, x_nu, y_nu, z_nu)

        # Point (4.0, 4.0, 4.0) -> sqrt(4)+sqrt(4)+sqrt(4) = 2+2+2=6
        @test Afunc_nu(SA[4.0, 4.0, 4.0]) ≈ 6.0

        # Point (1.0, 4.0, 9.0) -> 1+2+3=6
        @test Afunc_nu(SA[1.0, 4.0, 9.0]) ≈ 6.0

        # Cubic interpolation reproduces a trilinear field on nonuniform axes
        A_lin = [i + 2j + 3k for i in x_nu, j in y_nu, k in z_nu]
        Afunc_cubic = build_interpolator(RectilinearGrid, A_lin, x_nu, y_nu, z_nu, 3)
        @test Afunc_cubic(SA[2.0, 3.0, 5.0]) ≈ 23.0
    end

    @testset "Time-dependent field interpolation" begin
        # 1. Setup simple time-dependent field E(x, t) = x * t
        # We will use a dummy grid for spatial interpolation just to map x -> x
        # But effectively we want the loader to return a function E_t(x) = x * t_fixed.

        # 3 time steps: t = 0, 1, 2.
        times = [0.0, 1.0, 2.0]

        # Loader function: returns a callable E(x) -> SVector{3}
        # For testing, we verify that it is called lazily.
        load_counts = Dict{Int, Int}()

        function loader(i)
            if !haskey(load_counts, i)
                load_counts[i] = 0
            end
            load_counts[i] += 1

            t_val = times[i]
            # E = scalar * t * x
            return x -> SVector{3}(x[1] * t_val, x[2] * t_val, x[3] * t_val)
        end

        itp = LazyTimeInterpolator(times, loader; cache_size = 2)

        x = SVector(1.0, 2.0, 3.0)

        # Test t=0.0 (exact match)
        @test itp(x, 0.0) ≈ SVector(0.0, 0.0, 0.0)
        @test load_counts[1] == 1

        # Test t=1.0 (exact match)
        @test itp(x, 1.0) ≈ SVector(1.0, 2.0, 3.0)
        @test load_counts[2] == 1

        # Test t=0.5 (interpolation)
        # E(0.5) should be 0.5 * x
        @test itp(x, 0.5) ≈ SVector(0.5, 1.0, 1.5)
        # Should reuse loaded fields
        @test load_counts[3] == 1

        # Test t=1.5 (interpolation between 1 and 2)
        @test itp(x, 1.5) ≈ SVector(1.5, 3.0, 4.5)
        @test load_counts[3] == 2

        # Test extrapolation/clamping
        @test itp(x, 3.0) ≈ itp(x, 2.0) # Should clamp to end
        @test itp(x, -1.0) ≈ itp(x, 0.0) # Should clamp to start
        # L1 slot hit on slot_idx == 1 during clamped read
        @test itp(x, 0.5) ≈ SVector(0.5, 1.0, 1.5)
        @test itp(x, -1.0) ≈ SVector(0.0, 0.0, 0.0)

        # 2. Numerical field time-dependent test
        let
            # Define grid
            x_grid = range(0.0, 1.0, length = 4)
            y_grid = range(0.0, 1.0, length = 4)
            z_grid = range(0.0, 1.0, length = 4)

            # Create localized fields for t=0 and t=1
            B0 = fill(0.0, 3, 4, 4, 4)
            B1 = fill(0.0, 3, 4, 4, 4)

            # t=0: B = [1, 0, 0] everywhere
            B0[1, :, :, :] .= 1.0

            # t=1: B = [0, 2, 0] everywhere
            B1[2, :, :, :] .= 2.0

            times_num = [0.0, 1.0]

            # Loader for numerical field
            function loader_num(i)
                if i == 1
                    return build_interpolator(CartesianGrid, B0, x_grid, y_grid, z_grid)
                elseif i == 2
                    return build_interpolator(CartesianGrid, B1, x_grid, y_grid, z_grid)
                end
            end

            itp_num = LazyTimeInterpolator(times_num, loader_num)

            # Test point at center of grid
            pt = SA[0.5, 0.5, 0.5]

            # t=0 -> [1, 0, 0]
            @test itp_num(pt, 0.0) ≈ SA[1.0, 0.0, 0.0]

            # t=1 -> [0, 2, 0]
            @test itp_num(pt, 1.0) ≈ SA[0.0, 2.0, 0.0]

            # t=0.5 -> 0.5*B0 + 0.5*B1 = [0.5, 1.0, 0.0]
            @test itp_num(pt, 0.5) ≈ SA[0.5, 1.0, 0.0]

            # t=0.25 -> 0.75*B0 + 0.25*B1 = [0.75, 0.5, 0]
            @test itp_num(pt, 0.25) ≈ SA[0.75, 0.5, 0.0]

            # Warm L1 slab fast path should allocate zero bytes
            @test (@allocated itp_num(pt, 0.5)) == 0

            # Switching between cached slabs vs full LRU reload allocates 0 wrapper bytes
            B_fields = ntuple(_ -> copy(B0), 4)
            function loader_4(i)
                return build_interpolator(
                    CartesianGrid, B_fields[i], x_grid, y_grid, z_grid
                )
            end
            eval_pair(itp, x, a, b) = itp(x, a) + itp(x, b)

            itp_cached = LazyTimeInterpolator(0.0:1.0:3.0, loader_4; cache_size = 4)
            eval_pair(itp_cached, pt, 0.5, 2.5)
            @test (@allocated eval_pair(itp_cached, pt, 0.5, 2.5)) == 0

            itp_thrash = LazyTimeInterpolator(0.0:1.0:3.0, loader_4; cache_size = 2)
            eval_pair(itp_thrash, pt, 0.5, 2.5)
            loader_allocs = (@allocated loader_4(1))
            @test (@allocated eval_pair(itp_thrash, pt, 0.5, 2.5)) == 4 * loader_allocs
        end

        # 3. Default cache capacity and custom LRU eviction order
        let
            t_lru = 0.0:1.0:3.0
            counts = zeros(Int, 4)
            function lru_loader(i)
                counts[i] += 1
                v = Float64(i)
                return r -> SA[v * r[1], 0.0, 0.0]
            end

            itp_default = LazyTimeInterpolator(t_lru, i -> (r -> SA[Float64(i), 0.0, 0.0]))
            @test itp_default.cache.capacity == max(2, 2 * Threads.nthreads())

            itp_lru = LazyTimeInterpolator(t_lru, lru_loader; cache_size = 3)
            pt = SA[2.0, 0.0, 0.0]
            @test itp_lru(pt, 0.5) ≈ SA[3.0, 0.0, 0.0]
            @test itp_lru(pt, 1.5) ≈ SA[5.0, 0.0, 0.0]
            @test itp_lru(pt, 0.5) ≈ SA[3.0, 0.0, 0.0] # promotes 1 and 2; 3 is LRU
            @test counts == [1, 1, 1, 0]
            @test itp_lru(pt, 1.2) ≈ SA[4.4, 0.0, 0.0] # promotes 2 and 3; 1 is now LRU
            @test itp_lru(pt, 2.5) ≈ SA[7.0, 0.0, 0.0] # loads 4, evicts 1
            @test counts == [1, 1, 1, 1]
            @test itp_lru(pt, 1.5) ≈ SA[5.0, 0.0, 0.0] # hits {2, 3} without reload
            @test counts == [1, 1, 1, 1]
            @test itp_lru(pt, 0.5) ≈ SA[3.0, 0.0, 0.0] # reloads evicted 1
            @test counts == [2, 1, 1, 1]
        end

        # 4. Range O(1) lookup, integer range, mutation isolation, and functor loader
        let
            functor = _TestFieldLoader(2.0)
            pt = SA[1.0, 2.0, 3.0]

            t_range = 0.0:0.5:2.0
            t_vec = collect(t_range)
            itp_range = LazyTimeInterpolator(t_range, functor)
            itp_vec = LazyTimeInterpolator(t_vec, functor)

            t_vec[2] = 99.0 # Caller mutation must not alter internal grid
            for tq in (-0.5, 0.0, prevfloat(0.5), 0.5, nextfloat(0.5), 1.25, 2.0, 2.5)
                @test itp_range(pt, tq) ≈ itp_vec(pt, tq)
            end

            itp_lin = LazyTimeInterpolator(LinRange(0.0, 2.0, 5), functor)
            @test itp_lin(pt, 0.75) ≈ itp_vec(pt, 0.75)

            itp_int = LazyTimeInterpolator(0:2, functor)
            @test itp_int(pt, 0.5) ≈ SA[3.0, 6.0, 3.0]
            @test itp_int(pt, 1.5) ≈ SA[5.0, 10.0, 3.0]
        end

        # 5. Input validation before calling loader(1)
        let
            calls = Ref(0)
            function counted_loader(i)
                calls[] += 1
                return r -> SA[0.0, 0.0, 0.0]
            end

            @test_throws ArgumentError LazyTimeInterpolator([0.0], counted_loader)
            @test_throws ArgumentError LazyTimeInterpolator(["a", "b"], counted_loader)
            @test_throws ArgumentError LazyTimeInterpolator([0.0, NaN], counted_loader)
            @test_throws ArgumentError LazyTimeInterpolator([0.0, Inf], counted_loader)
            @test_throws ArgumentError LazyTimeInterpolator([0.0, 2.0, 1.0], counted_loader)
            @test_throws ArgumentError LazyTimeInterpolator([0.0, 1.0, 1.0], counted_loader)
            @test_throws ArgumentError LazyTimeInterpolator(
                [0.0, 1.0], counted_loader; cache_size = 1
            )
            @test_throws ArgumentError LazyTimeInterpolator(
                [0.0, 1.0], counted_loader; bc = :clamp
            )
            @test_throws ArgumentError LazyTimeInterpolator(
                [0.0, 0.4, 1.0], counted_loader; bc = PeriodicBC(endpoint = :exclusive)
            )
            @test_throws ArgumentError LazyTimeInterpolator(
                [0.0, 1.0, 2.0], counted_loader;
                bc = PeriodicBC(endpoint = :exclusive, period = 2.0),
            )
            @test_throws ArgumentError LazyTimeInterpolator(
                [0.0, 1.0, 2.0], counted_loader;
                bc = PeriodicBC(endpoint = :exclusive, period = NaN),
            )
            @test_throws ArgumentError LazyTimeInterpolator(
                [0.0, 1.0, 2.0], counted_loader; bc = PeriodicBC(period = 2.0)
            )
            @test calls[] == 0
            @test_throws ArgumentError LazyTimeInterpolator([0.0, 1.0], _ -> ())
        end

        # 6. Time boundary policies: FillExtrap, WrapExtrap, PeriodicBC
        let
            t_grid = 0.0:1.0:2.0
            vals = (SA[1.0, 0.0, 0.0], SA[2.0, 0.0, 0.0], SA[3.0, 0.0, 0.0])
            val_loader(i) = _ -> vals[i]
            pt = SA[0.0, 0.0, 0.0]

            itp_nan = LazyTimeInterpolator(t_grid, val_loader; bc = FillExtrap(NaN))
            @test itp_nan(pt, 0.0) == SA[1.0, 0.0, 0.0]
            @test itp_nan(pt, -1.0e-16) == SA[1.0, 0.0, 0.0]
            @test itp_nan(pt, 2.0 + 1.0e-16) == SA[3.0, 0.0, 0.0]
            @test all(isnan, itp_nan(pt, -1.0e-6))
            @test all(isnan, itp_nan(pt, 2.0 + 1.0e-6))

            itp_zero = LazyTimeInterpolator(t_grid, val_loader; bc = FillExtrap(0.0))
            @test itp_zero(pt, -0.1) == SA[0.0, 0.0, 0.0]
            @test itp_zero(pt, 2.1) == SA[0.0, 0.0, 0.0]
            @test itp_zero(pt, 1.5) ≈ SA[2.5, 0.0, 0.0]

            itp_svec = LazyTimeInterpolator(
                t_grid, val_loader; bc = FillExtrap(SA[9.0, 8.0, 7.0])
            )
            @test itp_svec(pt, -0.5) == SA[9.0, 8.0, 7.0]

            for periodic_bc in (WrapExtrap(), PeriodicBC())
                itp_wrap = LazyTimeInterpolator(t_grid, val_loader; bc = periodic_bc)
                @test itp_wrap(pt, 2.0) == SA[1.0, 0.0, 0.0]
                @test itp_wrap(pt, 2.5) ≈ SA[1.5, 0.0, 0.0]
                @test itp_wrap(pt, 0.5) ≈ SA[1.5, 0.0, 0.0]
                @test itp_wrap(pt, 2.5) ≈ SA[1.5, 0.0, 0.0] # reuses L1 slot after wrap
                @test itp_wrap(pt, -0.25) ≈ SA[2.75, 0.0, 0.0]
                @test itp_wrap(pt, -1.0e-18) ≈ SA[1.0, 0.0, 0.0]
            end

            itp_excl = LazyTimeInterpolator(
                t_grid, val_loader; bc = PeriodicBC(endpoint = :exclusive)
            )
            @test itp_excl(pt, 2.0) == SA[3.0, 0.0, 0.0]
            @test itp_excl(pt, 2.5) ≈ SA[2.0, 0.0, 0.0]
            @test itp_excl(pt, 3.5) ≈ SA[1.5, 0.0, 0.0]
            @test itp_excl(pt, -0.5) ≈ SA[2.0, 0.0, 0.0]

            itp_excl_vec = LazyTimeInterpolator(
                [0.0, 1.0, 2.0], val_loader; bc = PeriodicBC(endpoint = :exclusive)
            )
            @test itp_excl_vec(pt, 2.5) ≈ SA[2.0, 0.0, 0.0]

            itp_excl_nu = LazyTimeInterpolator(
                [0.0, 0.8, 2.0], val_loader;
                bc = PeriodicBC(endpoint = :exclusive, period = 3.5),
            )
            @test itp_excl_nu(pt, 2.75) ≈ SA[2.0, 0.0, 0.0]
            @test itp_excl_nu(pt, -0.75) ≈ SA[2.0, 0.0, 0.0]
        end

        # 7. Exact-node NaN safety and t = NaN handling
        let
            pt = SA[1.0, 2.0, 3.0]
            nan_v = SA[NaN, NaN, NaN]
            itp_a = LazyTimeInterpolator(
                [0.0, 1.0],
                i -> let v = i == 1 ? SA[1.0, 2.0, 3.0] : nan_v
                    _ -> v
                end,
            )
            @test itp_a(pt, 0.0) == SA[1.0, 2.0, 3.0]
            @test all(isnan, itp_a(pt, NaN))

            itp_b = LazyTimeInterpolator(
                [0.0, 1.0],
                i -> let v = i == 1 ? nan_v : SA[4.0, 5.0, 6.0]
                    _ -> v
                end,
            )
            @test itp_b(pt, 1.0) == SA[4.0, 5.0, 6.0]
        end

        # 8. Shared multi-field loader (Tuple & NamedTuple) and particle tracing
        let
            t_grid = 0.0:1.0:2.0
            counts = zeros(Int, 3)
            function tuple_loader(i)
                counts[i] += 1
                s = t_grid[i]
                return (
                    r -> SA[1.0e-3 * s, 0.0, 0.0],
                    r -> SA[0.0, 0.0, 1.0e-8 * (1.0 + s)],
                )
            end

            multi = LazyTimeInterpolator(t_grid, tuple_loader; cache_size = 3)
            @test length(multi) == 2
            E_itp, B_itp = multi
            @test E_itp === multi[1]
            @test B_itp === multi[2]
            @test collect(multi) == [E_itp, B_itp]
            @test_throws BoundsError multi[3]

            pt = SA[0.1, 0.2, 0.3]
            @test E_itp(pt, 0.5) ≈ SA[0.5e-3, 0.0, 0.0]
            @test B_itp(pt, 0.5) ≈ SA[0.0, 0.0, 1.5e-8]
            @test multi(pt, 0.5) == (E_itp(pt, 0.5), B_itp(pt, 0.5))
            @test counts == [1, 1, 0]

            param = prepare(; E = E_itp, B = B_itp, species = Proton)
            param_erased = prepare(; E = E_itp, B = B_itp, species = Proton, erased = true)
            state0 = SA[0.0, 0.0, 0.0, 0.0, 1.0e4, 0.0]
            prob = TraceProblem(state0, (0.0, 1.5), param)
            prob_e = TraceProblem(state0, (0.0, 1.5), param_erased)
            sol = solve(prob, Tsit5())
            sol_e = solve(prob_e, Tsit5())
            @test sol[end] ≈ sol_e[end]
            @test all(c -> c <= 1, counts)

            nt_itp = LazyTimeInterpolator(
                t_grid,
                i -> (
                    E = r -> SA[Float64(i), 0.0, 0.0],
                    B = r -> SA[0.0, 0.0, 2.0 * i],
                ),
            )
            (; E, B) = nt_itp
            @test E === nt_itp[:E]
            @test B === nt_itp[:B]
            @test keys(nt_itp) == (:E, :B)
            @test :E in propertynames(nt_itp)
            @test nt_itp.times == t_grid
            @test_throws KeyError nt_itp[:C]
            @test E(pt, 0.5) ≈ SA[1.5, 0.0, 0.0]
            @test B(pt, 0.5) ≈ SA[0.0, 0.0, 3.0]
            @test nt_itp(pt, 0.5) == (E = E(pt, 0.5), B = B(pt, 0.5))
        end

        # 9. Multi-threaded evaluation without cache thrashing
        let
            t_grid = 0.0:1.0:7.0
            counts = [Threads.Atomic{Int}(0) for _ in eachindex(t_grid)]
            function mt_loader(i)
                Threads.atomic_add!(counts[i], 1)
                v = Float64(i - 1)
                return r -> SA[v * r[1], v * r[2], v * r[3]]
            end

            itp_mt = LazyTimeInterpolator(t_grid, mt_loader; cache_size = 8)
            pt = SA[1.0, -2.0, 0.5]
            t_queries = [mod(0.37 * k, 7.0) for k in 1:400]
            results = Vector{SVector{3, Float64}}(undef, length(t_queries))
            Threads.@threads for k in eachindex(t_queries)
                results[k] = itp_mt(pt, t_queries[k])
            end
            @test all(k -> results[k] ≈ t_queries[k] * pt, eachindex(t_queries))
            @test all(c -> c[] == 1, counts)
        end
    end

    @testset "Gyroradius Utility" begin
        # From test_gyroradius.jl
        @testset "Non-relativistic" begin
            # Uniform B field
            B0 = 1.0e-8
            B_func(x, t) = SA[0.0, 0.0, B0]

            # Particle parameters
            q = Proton.q
            m = Proton.m

            # Initial state: v perpendicular to B
            v_perp = 1.0e5
            x0 = SA[0.0, 0.0, 0.0]
            v0 = SA[v_perp, 0.0, 0.0]
            stateinit = [x0..., v0...]
            tspan = (0.0, 1.0)

            param = prepare(; B = B_func, species = Proton) # Proton
            prob = ODEProblem(trace!, stateinit, tspan, param)
            sol = solve(prob, Tsit5(); dt = 1.0e-6)

            # Theoretical gyroradius
            # r = m * v_perp / (q * B)
            r_expected = m * v_perp / (q * B0)

            r_calc = get_gyroradius(sol, 0.5)
            @test r_calc ≈ r_expected rtol = 1.0e-5
        end

        @testset "Relativistic" begin
            # Uniform B field
            B0 = 0.01
            B_func(x, t) = SA[0.0, 0.0, B0]

            # Particle parameters
            q = Electron.q
            m = Electron.m
            c = TestParticle.c

            # Initial state: relativistic velocity
            # Let v = 0.5c
            # γ = 1/sqrt(1-0.5^2) = 1/sqrt(0.75) ≈ 1.1547
            # u = γv
            v_mag = 0.5 * c
            gamma = 1.0 / sqrt(1 - (v_mag / c)^2)
            u_perp = gamma * v_mag

            x0 = SA[0.0, 0.0, 0.0]
            u0 = SA[u_perp, 0.0, 0.0] # γv
            stateinit = [x0..., u0...]
            tspan = (0.0, 1.0e-9)

            param = prepare(; B = B_func, species = Electron)
            prob = ODEProblem(trace_relativistic!, stateinit, tspan, param)
            sol = solve(prob, Vern6(); dt = 1.0e-10) # small dt for small tspan

            # Theoretical relativistic gyroradius
            # r = p_perp / (q * B) = m * (γv)_perp / (q * B)
            r_expected = m * u_perp / (abs(q) * B0)

            r_calc = get_gyroradius(sol, 0.5e-9)
            @test r_calc ≈ r_expected rtol = 1.0e-3

            # The drift frame is taken from the true velocity whether the
            # equations are solved in place, where the solver wraps them, or not.
            E_drift(x, t) = SA[0.0, 0.1 * c * B0, 0.0]
            param_E = prepare(; E = E_drift, B = B_func, species = Electron)
            r_iip = get_gyroradius(
                solve(
                    ODEProblem(trace_relativistic!, stateinit, tspan, param_E),
                    Vern6();
                    dt = 1.0e-10,
                ),
                0.0,
            )
            r_oop = get_gyroradius(
                solve(
                    ODEProblem(trace_relativistic, SVector{6}(stateinit), tspan, param_E),
                    Vern6();
                    dt = 1.0e-10,
                ),
                0.0,
            )
            @test r_iip ≈ r_oop
        end

        @testset "Normalized Relativistic" begin
            B0 = 1.0
            B_func(x, t) = SA[0.0, 0.0, B0]
            v_mag = 0.5
            gamma = 1.0 / sqrt(1 - v_mag^2)
            u_perp = gamma * v_mag

            x0 = SA[0.0, 0.0, 0.0]
            u0 = SA[u_perp, 0.0, 0.0] # γv
            stateinit = [x0..., u0...]
            tspan = (0.0, 1.0)

            # In the E × B drift frame, r = γ |v - v_E| / B with v = γv / γ.
            E_drift(x, t) = SA[0.0, 0.1, 0.0]
            param_E = prepare(; E = E_drift, B = B_func, q = 1.0, m = 1.0, c = 1.0)
            sol = solve(TraceProblem{RelativisticOrbit}(stateinit, tspan, param_E), Vern6())
            @test get_gyroradius(sol, 0.0) ≈ gamma * (v_mag - 0.1) / B0
        end

        @testset "Zero Field" begin
            # B = 0 -> r = Inf
            B_func(x, t) = SA[0.0, 0.0, 0.0]

            x0 = SA[0.0, 0.0, 0.0]
            v0 = SA[1.0, 0.0, 0.0]
            stateinit = [x0..., v0...]
            tspan = (0.0, 1.0)

            param = prepare(; B = B_func, species = Proton)
            prob = ODEProblem(trace!, stateinit, tspan, param)
            sol = solve(prob, Tsit5(); dt = 1.0e-6)

            @test get_gyroradius(sol, 0.5) == Inf
        end

        @testset "ExB Drift Correction" begin
            # B = 10 nT, E in y direction
            B0 = 10.0e-9
            E0 = 1.0e-4 # V/m
            B_func(x, t) = SA[0.0, 0.0, B0]
            E_func(x, t) = SA[0.0, E0, 0.0]

            # Drift velocity: v_E = (E x B) / B^2
            # E = (0, E0, 0), B = (0, 0, B0)
            # E x B = (E0*B0, 0, 0)
            # v_E = (E0/B0, 0, 0)
            v_drift = E0 / B0 # 1e-4 / 10e-9 = 10,000 m/s

            # Initial state: particle with exactly the drift velocity
            x0 = SA[0.0, 0.0, 0.0]
            v0 = SA[v_drift, 0.0, 0.0]
            stateinit = [x0..., v0...]
            tspan = (0.0, 1.0)

            param = prepare(; E = E_func, B = B_func, species = Proton)
            prob = ODEProblem(trace!, stateinit, tspan, param)
            sol = solve(prob, Tsit5(); dt = 1.0e-6)

            # With pure drift, gyroradius should be effectively 0
            r_calc = get_gyroradius(sol, 0.5)
            @test r_calc ≈ 0.0 atol = 1.0e-3
        end

        @testset "Vector Dispatch" begin
            species = Proton
            B0 = 1.0e-8
            v_perp = 1.0e5

            # Case 1: Vector inputs for V and B, same result as scalar
            V = SA[v_perp, 0.0, 0.0]
            B = SA[0.0, 0.0, B0]
            r_scalar = get_gyroradius(v_perp, B0; species)
            r_vector = get_gyroradius(V, B; species)
            @test r_vector ≈ r_scalar

            # Case 2: Vector inputs with E field correction
            E0 = 1.0e-4
            E = SA[0.0, E0, 0.0]
            B_vec = SA[0.0, 0.0, 10.0e-9] # same as ExB drift correction test
            v_drift = E0 / 10.0e-9
            V_drift_vec = SA[v_drift, 0.0, 0.0]

            # Pure drift should give ~0 gyroradius
            r_drift = get_gyroradius(V_drift_vec, B_vec, E; species)
            @test r_drift ≈ 0.0 atol = 1.0e-3

            # Compare with explicit scalar calculation without E field (which would be wrong)
            # Without E, r would be m*v_drift / qB
            r_wrong = get_gyroradius(v_drift, 10.0e-9; species)
            @test r_wrong > 0.1 # Should be large
        end
    end

    @testset "Curvature Radius" begin
        # From test_curvature.jl
        function B_circular(x, t)
            r = hypot(x[1], x[3])
            r == 0 && return SA[0.0, 0.0, 0.0]
            # Magnitude = r
            # Vector = (-z, 0, x). Norm = r.
            # B = (-z, 0, x)
            return SA[-x[3], 0.0, x[1]]
        end

        @testset "Zero Field" begin
            B_zero(x, t) = SA[0.0, 0.0, 0.0]
            x = SA[1.0, 0.0, 0.0]
            @test get_curvature_radius(x, 0.0, B_zero) == Inf
            @test get_curvature_radius(x, 0.0, ZeroField()) == Inf
        end

        @testset "Uniform Field" begin
            B_uniform(x, t) = SA[0.0, 0.0, 1.0]
            x = SA[1.0, 0.0, 0.0]
            @test get_curvature_radius(x, 0.0, B_uniform) == Inf
        end

        @testset "Circular Field" begin
            # Field lines are circles in x-z plane: B = (-z, 0, x)
            # Radius of curvature at (R, 0, 0) is R.
            R = 5.0
            @test get_curvature_radius(SA[R, 0.0, 0.0], 0.0, B_circular) ≈ R
            @test get_curvature_radius(SA[0.0, 0.0, R], 0.0, B_circular) ≈ R

            theta = π / 4
            @test get_curvature_radius(
                SA[R * cos(theta), 0.0, R * sin(theta)], 0.0, B_circular
            ) ≈ R
        end

        @testset "Adiabaticity" begin
            # Adiabaticity ϵ = ρ / Rc.
            # With R=5, q=1, m=2, μ=0.5:
            # Rc = R = 5.0, |B| = R = 5.0
            # ρ = sqrt(2*μ*m/|B|) / q ≈ 0.632
            # ϵ ≈ 0.126

            R = 5.0
            r = SA[R, 0.0, 0.0]

            q = 1.0
            m = 2.0
            μ = 0.5

            val = get_adiabaticity(r, B_circular, q, m, μ, 0.0)
            ρ_expected = sqrt(2 * μ * m / R) / q
            Rc_expected = R
            @test val ≈ ρ_expected / Rc_expected

            # Test dispatch
            ts = Particle(; q, m)
            @test get_adiabaticity(r, B_circular, μ, 0.0; species = ts) ≈ val

            # Test Default Proton
            # val_p = get_adiabaticity(r, B_circular, 1e-19, 0.0) # μ ~ 1e-19
            # just check it runs
            @test isfinite(get_adiabaticity(r, B_circular, 1.0e-19, 0.0))

            # Test Negative Charge
            # Should result in positive adiabaticity due to abs(q)
            q_neg = -1.0
            val_neg = get_adiabaticity(r, B_circular, q_neg, m, μ, 0.0)
            @test val_neg > 0
            @test val_neg ≈ val

            # Test Zero B Field
            # Should return Inf
            B_zero_test(x, t) = SA[0.0, 0.0, 0.0]
            @test get_adiabaticity(r, B_zero_test, q, m, μ, 0.0) == Inf
            # Simple setup for Solution Dispatch
            B0 = 1.0e-8
            # Define fields as closures to capture B0, or just use constant
            B_func_disp(x, t) = SA[0.0, 0.0, 1.0e-8]
            B_func_disp(x) = B_func_disp(x, 0.0)

            # FO Solution
            x0 = SA[1.0, 0.0, 0.0]
            v0 = SA[0.0, 1.0e5, 0.0]
            stateinit = [x0..., v0...]
            tspan = (0.0, 1.0e-4) # Short duration
            param_fo = prepare(; B = B_func_disp, species = Proton)
            prob_fo = ODEProblem(trace!, stateinit, tspan, param_fo)
            sol_fo = solve(prob_fo, Tsit5(); dt = 1.0e-6)

            # Test vector output
            ε_fo = get_adiabaticity(sol_fo)
            @test length(ε_fo) == length(sol_fo.t)
            @test all(isfinite, ε_fo)
            # Uniform field -> 0
            @test all(ε_fo .== 0.0)

            # Test scalar output
            ε_fo_scalar = get_adiabaticity(sol_fo, 0.5e-4)
            @test ε_fo_scalar == 0.0

            # GC Solution
            param_gc = prepare(; B = B_func_disp, species = Proton)
            prob_gc = ODEProblem(trace_gc!, TP.full_to_gc(stateinit, param_gc), tspan, param_gc)
            sol_gc = solve(prob_gc, Tsit5(); dt = 1.0e-6)

            # Test vector output
            ε_gc = get_adiabaticity(sol_gc)
            @test length(ε_gc) == length(sol_gc.t)
            @test all(ε_gc .== 0.0)

            # Test scalar output
            ε_gc_scalar = get_adiabaticity(sol_gc, 0.5e-4)
            @test ε_gc_scalar == 0.0
        end
    end

    @testset "ZeroField Unitful" begin
        # Check that ZeroField returns ZeroVector for Unitful types
        zf = ZeroField()
        # Unitful input
        x = [1.0, 0.0, 0.0]u"m"
        t = 0.0u"s"

        # Call with (y, t) check line 34 in zero.jl
        res = zf(x, t)
        @test res isa TP.ZeroVector

        # Call with (y) check line 43 in zero.jl
        res2 = zf(x)
        @test res2 isa TP.ZeroVector

        # Check operations
        B_val = [0.0, 0.0, 1.0]u"T"
        @test res + B_val == B_val
        @test B_val + res == B_val
    end

    @testset "prepare keyword with Unitful grids" begin
        x = [0.0, 1.0]u"m"
        y = [0.0, 1.0]u"m"
        z = [0.0, 1.0]u"m"
        B1 = zeros(3, 2)
        B2 = zeros(3, 2, 2)
        B3 = zeros(3, 2, 2, 2)

        p1 = prepare(;
            B = build_interpolator(B1, (x,); bc = TestParticle.ClampExtrap())
        )
        @test p1.B isa TP.Field
        @test p1.E isa TP.ZeroField

        p2 = prepare(;
            B = build_interpolator(B2, (x, y); bc = TestParticle.FillExtrap(NaN))
        )
        @test p2.B isa TP.Field
        @test p2.E isa TP.ZeroField

        p3 = prepare(;
            B = build_interpolator(B3, (x, y, z); bc = TestParticle.FillExtrap(NaN))
        )
        @test p3.B isa TP.Field
        @test p3.E isa TP.ZeroField
    end

    @testset "ZeroVector Operations" begin
        zv = TP.ZeroVector()
        v = SA[1.0, 2.0, 3.0]

        # Arithmetic
        @test (zv + zv) isa TP.ZeroVector
        @test (zv - zv) isa TP.ZeroVector
        @test (zv + v) == v
        @test (v + zv) == v
        @test (zv - v) == -v
        @test (v - zv) == v
        @test (zv * 5) isa TP.ZeroVector
        @test (5 * zv) isa TP.ZeroVector
        @test (zv / 5) isa TP.ZeroVector
        @test (zv × v) isa TP.ZeroVector
        @test (v × zv) isa TP.ZeroVector
    end

    @testset "Virtual Detector" begin
        # T1: Straight-line crossing
        t_array = collect(0.0:1.0:20.0)
        u_array = [SA[-10.0 + t, 0.0, 0.0, 1.0, 0.0, 0.0] for t in t_array]
        sol1 = MockSol(t_array, u_array)

        center = Point(0.0, 0.0, 0.0)
        radius = 5.0
        orientation = Vec(1.0, 0.0, 0.0)
        detector = Disk(Plane(center, orientation), radius)

        area = pi * radius^2
        n_flux1, v_flux1 = get_particle_flux(sol1, detector)
        @test n_flux1 ≈ 1.0 / area && v_flux1 ≈ SA[1.0, 0.0, 0.0] / area

        # Test get_particle_crossings (raw)
        vs1, ws1 = get_particle_crossings(sol1, detector)
        @test length(vs1) == 1 && sum(ws1) == 1.0 &&vs1[1] ≈ SA[1.0, 0.0, 0.0]

        # T2: Missed crossing (distance outside radius)
        u_array_miss = [SA[-10.0 + t, 10.0, 0.0, 1.0, 0.0, 0.0] for t in t_array]
        sol2 = MockSol(t_array, u_array_miss)
        n_flux2, v_flux2 = get_particle_flux(sol2, detector)
        @test n_flux2 == 0.0 && v_flux2 == zero(SVector{3, Float64})

        # T3: Missed crossing (orientation parallel)
        u_array_para = [SA[5.0, -10.0 + t, 0.0, 0.0, 1.0, 0.0] for t in t_array]
        sol3 = MockSol(t_array, u_array_para)
        n_flux3, v_flux3 = get_particle_flux(sol3, detector)
        @test n_flux3 == 0.0 && v_flux3 == zero(SVector{3, Float64})

        # Test Ensemble
        sols = [sol1, sol2, sol3]
        n_flux_all, v_flux_all = get_particle_flux(sols, detector, 1.0)
        @test n_flux_all ≈ 1.0 / area && v_flux_all ≈ SA[1.0, 0.0, 0.0] / area

        # Test Ensemble with vector weights
        weights = [1.0, 2.0, 3.0]
        n_flux_vw, v_flux_vw = get_particle_flux(sols, detector, weights)
        @test n_flux_vw ≈ 1.0 / area # sol1 crosses (1.0), others miss

        # Test Ensemble where multiple cross
        sols2 = [sol1, sol1, sol2]
        weights2 = [1.0, 2.0, 3.0]
        n_flux_vw2, v_flux_vw2 = get_particle_flux(sols2, detector, weights2)
        @test n_flux_vw2 ≈ 3.0 / area &&
            v_flux_vw2 ≈ SA[1 * 1.0 + 1 * 2.0 + 0 * 3.0, 0.0, 0.0] / area

        # T4: Weighted Disk flux
        n_flux_w, v_flux_w = get_particle_flux(sol1, detector, 2.0)
        @test n_flux_w ≈ 2.0 / area && v_flux_w ≈ SA[2.0, 0.0, 0.0] / area

        # T5: Plane crossing (weighted raw data)
        detector_plane = Plane(center, orientation)
        vs_p, ws_p = get_particle_crossings(sol1, detector_plane, 3.0)
        @test length(vs_p) == 1 && sum(ws_p) == 3.0
        @test vs_p[1] ≈ SA[1.0, 0.0, 0.0]

        # T6: Sphere crossing (two crossings)
        detector_sphere = Sphere(center, 5.0)
        n_flux_s, v_flux_s = get_particle_flux(sol1, detector_sphere)
        sphere_area = 4π * 5.0^2
        @test n_flux_s ≈ 2.0 / sphere_area &&
            v_flux_s ≈ SA[2.0, 0.0, 0.0] / sphere_area

        # Test "Equivalence"
        # Particle A: weight 2, velocity 1
        uA = [SA[-10.0 + t, 0.0, 0.0, 1.0, 0.0, 0.0] for t in t_array]
        solA = MockSol(t_array, uA)
        # Particle B: weight 1, velocity 2
        uB = [SA[-10.0 + 2t, 0.0, 0.0, 2.0, 0.0, 0.0] for t in t_array]
        solB = MockSol(t_array, uB)

        vsA, wsA = get_particle_crossings(solA, detector, 2.0)
        vsB, wsB = get_particle_crossings(solB, detector, 1.0)

        @test vsA[1][1] == 1.0 && wsA[1] == 2.0
        @test vsB[1][1] == 2.0 && wsB[1] == 1.0

        nfA, vfA = get_particle_flux(solA, detector, 2.0)
        nfB, vfB = get_particle_flux(solB, detector, 1.0)
        @test nfA == 2.0 / area && vfA[1] == 2.0 / area
        @test nfB == 1.0 / area && vfB[1] == 2.0 / area
    end

    @testset "Multiple Detector Flux" begin
        # Solution: x starts at 0, moves to 2 in 2 seconds (v=1)
        sol = MockSol([0.0, 2.0], [SA[0, 0, 0, 1, 0, 0], SA[2, 0, 0, 1, 0, 0]])
        sols = [sol]
        weights = [1.0]

        # Detectors at x=0.5 and x=1.5
        d1 = Disk(Plane(Point(0.5, 0.0, 0.0), Vec(1.0, 0.0, 0.0)), 5.0)
        d2 = Disk(Plane(Point(1.5, 0.0, 0.0), Vec(1.0, 0.0, 0.0)), 5.0)
        detectors = [d1, d2]
        area = pi * 5.0^2

        # Test multiple detectors flux (Disk/Sphere only)
        n_fluxes, v_fluxes = get_particle_flux(sols, detectors, 1.0)
        @test length(n_fluxes) == 2 && n_fluxes[1] ≈ 1.0 / area && n_fluxes[2] ≈ 1.0 / area
        @test v_fluxes[1] ≈ v_fluxes[2] ≈ SA[1.0, 0.0, 0.0] / area
    end

    @testset "get_particle_crossings Ensemble & Keywords" begin
        sol = MockSol([0.0, 2.0], [SA[0, 0, 0, 1, 0, 0], SA[2, 0, 0, 1, 0, 0]])
        sols = [sol, sol]

        d = Disk(Plane(Point(1.0, 0.0, 0.0), Vec(1.0, 0.0, 0.0)), 5.0)

        # Test ensemble with scalar weights (via repeated)
        vs, ws = get_particle_crossings(sols, d, 2.5)
        @test length(vs) == 2 && all(w == 2.5 for w in ws)

        # Test keyword argument wrapper (singular surface)
        vs_kw, ws_kw = get_particle_crossings(sols, d, 3.0)
        @test length(vs_kw) == 2 && all(w == 3.0 for w in ws_kw)

        # Test keyword argument wrapper (multiple surfaces)
        ds = [d, d]
        vs_mkw, ws_mkw = get_particle_crossings(sols, ds, 4.0)
        @test length(vs_mkw) == 2 && length(vs_mkw[1]) == 2 &&
            all(w == 4.0 for w in ws_mkw[1])
    end

    @testset "First Crossing" begin
        # Linear motion through z=0 at t=10
        t_array = collect(0.0:1.0:20.0)
        u_array = [SA[0.0, 0.0, -10.0 + t, 0.0, 0.0, 1.0] for t in t_array]
        sol = MockSol(t_array, u_array)

        # Plane at z=0 (t=10)
        center = Point(0.0, 0.0, 0.0)
        orientation = Vec(0.0, 0.0, 1.0)
        surf = Plane(center, orientation)

        state = get_first_crossing(sol, surf)
        @test state ≈ SA[0.0, 0.0, 0.0, 0.0, 0.0, 1.0]

        # No intersection
        surf_miss = Plane(Point(0.0, 0.0, 20.0), orientation)
        state_miss = get_first_crossing(sol, surf_miss)
        @test all(isnan, state_miss)
    end

    @testset "EnsembleSolution Dispatches" begin
        t_array = collect(0.0:1.0:20.0)
        u_array = [SA[-10.0 + t, 0.0, 0.0, 1.0, 0.0, 0.0] for t in t_array]
        sol1 = MockSol(t_array, u_array)
        sols_vec = [sol1, sol1]
        sim = SciMLBase.EnsembleSolution(sols_vec, 0.0, true)

        center = Point(0.0, 0.0, 0.0)
        radius = 5.0
        orientation = Vec(1.0, 0.0, 0.0)
        detector = Disk(Plane(center, orientation), radius)

        # get_particle_crossings (singular)
        vs, ws = get_particle_crossings(sim, detector, 1.0)
        @test length(vs) == 2 && all(w == 1.0 for w in ws)

        # get_particle_crossings (plural)
        vs_p, ws_p = get_particle_crossings(sim, [detector, detector], 2.0)
        @test length(vs_p) == 2 && length(vs_p[1]) == 2

        # get_particle_flux
        n_flux, v_flux = get_particle_flux(sim, detector, 1.0)
        area = pi * radius^2
        @test n_flux ≈ 2.0 / area
        @test v_flux ≈ SA[2.0, 0.0, 0.0] / area

        # get_particle_flux (multiple surfaces, scalar weight)
        n_fluxes, v_fluxes = get_particle_flux(sim, [detector, detector], 1.0)
        @test length(n_fluxes) == 2 && n_fluxes[1] ≈ 2.0 / area

        # get_particle_flux (multiple surfaces, vector weight)
        n_fluxes_v, v_fluxes_v = get_particle_flux(sim, [detector, detector], [1.0, 2.0])
        @test n_fluxes_v[1] ≈ 3.0 / area

        # get_particle_crossings (non-scalar weights)
        vs_w, ws_w = get_particle_crossings(sim, detector, [1.0, 2.0])
        @test sum(ws_w) == 3.0

        # get_particle_crossings (multiple surfaces, non-scalar weights)
        vs_mw, ws_mw = get_particle_crossings(sim, [detector, detector], [1.0, 2.0])
        @test length(vs_mw) == 2 && length(ws_mw) == 2 && sum(ws_mw[1]) == 3.0

        # get_first_crossing (EnsembleSolution)
        sts = get_first_crossing(sim, detector)
        @test length(sts) == 2
        @test all(st ≈ SA[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for st in sts)
    end

    @testset "Meshes Grid Helpers" begin
        x, y, z = uniform_grid(5, 6, 7)

        # Test CartesianGrid
        cart_grid = cartesian_grid(x, y, z)

        grid_coords = TP.makegrid(cart_grid)
        @test grid_coords[1] ≈ x
        @test grid_coords[2] ≈ y
        @test grid_coords[3] ≈ z

        centers = TP.get_cell_centers(cart_grid)
        @test centers[1][1] ≈ (x[1] + x[2]) / 2

        # Test RectilinearGrid
        rect_grid = RectilinearGrid(x, y, z)
        rect_coords = TP.makegrid(rect_grid)
        @test ustrip.(rect_coords[1]) ≈ x
        @test ustrip.(rect_coords[2]) ≈ y
        @test ustrip.(rect_coords[3]) ≈ z

        rect_centers = TP.get_cell_centers(rect_grid)
        @test ustrip.(rect_centers[1])[1] ≈ (x[1] + x[2]) / 2

        # Test prepare for RectilinearGrid
        B = fill(0.0, 3, length(x), length(y), length(z))
        E = fill(0.0, 3, length(x), length(y), length(z))
        B[3, :, :, :] .= 1.0e-8

        param = prepare(;
            E = build_interpolator(E, rect_grid; bc = TestParticle.FillExtrap(NaN)),
            B = build_interpolator(B, rect_grid; bc = TestParticle.FillExtrap(NaN))
        )
        @test param.q2m ≈ Proton.q / Proton.m
    end
end

end # module test_utility
