@enum ScenarioKind::Int32 begin
    SCENARIO_DIPOLE = Int32(1)
    SCENARIO_EXB = Int32(2)
    SCENARIO_XLINE = Int32(3)
    SCENARIO_CURVATURE = Int32(4)
end

@enum SolverKind::Int32 begin
    SOLVER_BORIS = Int32(1)
    SOLVER_MB4 = Int32(2)
    SOLVER_MB6 = Int32(3)
end

const SCENARIO_NAMES = String[
    "Earth Dipole",
    "ExB Drift",
    "Reconnection X-Line",
    "Curvature Drift",
]

const SOLVER_NAMES = String["Boris", "MB4", "MB6"]
const SPECIES_NAMES = String["Proton", "Electron"]

const MU0_OVER_4PI = 1.0e-7

struct DipoleBField end

@inline function (::DipoleBField)(r::AbstractVector)
    x, y, z = r[1], r[2], r[3]
    r2 = muladd(x, x, muladd(y, y, z * z))
    r_mag = sqrt(max(r2, 1.0))
    inv_r3 = inv(r2 * r_mag)
    inv_r5 = inv_r3 / r2
    m = TestParticle.BMoment_Earth
    mdotr = muladd(m[1], x, muladd(m[2], y, m[3] * z))
    return MU0_OVER_4PI * (3.0 * mdotr * inv_r5 * r - m * inv_r3)
end

struct ConstVecField
    val::SVector{3, Float64}
end

@inline (f::ConstVecField)(::AbstractVector) = f.val

struct XLineBField
    b0::Float64
    bn::Float64
    l::Float64
end

@inline function (f::XLineBField)(r::AbstractVector)
    return SA[f.b0 * tanh(r[3] / f.l), 0.0, f.bn * r[1] / f.l]
end

struct CurvedBField
    b0_tesla::Float64
end

@inline function (f::CurvedBField)(r::AbstractVector)
    rho2 = max(muladd(r[1], r[1], r[2] * r[2]), 1.0e-12)
    scale = f.b0_tesla / rho2
    return SA[r[2] * scale, -r[1] * scale, 0.0]
end

struct SliderSpec
    label::String
    unit::String
    min_val::Float32
    max_val::Float32
    is_int::Bool
end

mutable struct SimParams
    scenario::Int32
    solver::Int32
    species::Int32
    p1::Float64
    p2::Float64
    p3::Float64
    p4::Float64
    show_full::Bool
    show_gc::Bool
    show_guides::Bool
end

function SimParams(; scenario::Int32 = Int32(SCENARIO_DIPOLE))
    params = SimParams(
        scenario,
        Int32(SOLVER_BORIS),
        Int32(1),
        50.0,
        45.0,
        2.5,
        8.0,
        true,
        true,
        true,
    )
    default_params!(params, scenario)
    return params
end

function default_params!(params::SimParams, scenario::Int32)::Nothing
    params.scenario = scenario
    if scenario == Int32(SCENARIO_DIPOLE)
        params.species = Int32(1)
        params.p1 = 50.0
        params.p2 = 45.0
        params.p3 = 2.5
        params.p4 = 8.0
    elseif scenario == Int32(SCENARIO_EXB)
        params.species = Int32(1)
        params.p1 = 0.5
        params.p2 = 10.0
        params.p3 = 1.0
        params.p4 = 40.0
    elseif scenario == Int32(SCENARIO_XLINE)
        params.species = Int32(1)
        params.p1 = 1.0
        params.p2 = 0.1
        params.p3 = 1.0
        params.p4 = 80.0
    else
        params.species = Int32(1)
        params.p1 = 10.0
        params.p2 = 1.0
        params.p3 = 0.2
        params.p4 = 40.0
    end
    return nothing
end

function slider_specs(scenario::Int32)::NTuple{4, SliderSpec}
    if scenario == Int32(SCENARIO_DIPOLE)
        return (
            SliderSpec("Ek [MeV]", "MeV", 5.0f0, 100.0f0, true),
            SliderSpec("Pitch [deg]", "deg", 15.0f0, 85.0f0, true),
            SliderSpec("L-Shell [Re]", "Re", 1.8f0, 4.0f0, false),
            SliderSpec("Time [s]", "s", 1.0f0, 15.0f0, false),
        )
    elseif scenario == Int32(SCENARIO_EXB)
        return (
            SliderSpec("Ex [nV/m]", "nV/m", 0.0f0, 8.0f0, false),
            SliderSpec("Bz [nT]", "nT", 5.0f0, 25.0f0, false),
            SliderSpec("vy0 [m/s]", "m/s", 0.0f0, 2.0f0, false),
            SliderSpec("Time [s]", "s", 10.0f0, 60.0f0, false),
        )
    elseif scenario == Int32(SCENARIO_XLINE)
        return (
            SliderSpec("Ek [keV]", "keV", 0.2f0, 10.0f0, false),
            SliderSpec("Ey [mV/m]", "mV/m", 0.0f0, 0.5f0, false),
            SliderSpec("Bn [nT]", "nT", 0.2f0, 4.0f0, false),
            SliderSpec("Time [s]", "s", 5.0f0, 120.0f0, false),
        )
    else
        return (
            SliderSpec("B0 [nT]", "nT", 5.0f0, 25.0f0, false),
            SliderSpec("vy0 [m/s]", "m/s", 0.2f0, 2.0f0, false),
            SliderSpec("vz0 [m/s]", "m/s", 0.0f0, 1.0f0, false),
            SliderSpec("Time [s]", "s", 10.0f0, 60.0f0, false),
        )
    end
end

mutable struct TrajectoryData
    ts::Vector{Float64}
    xs::Vector{Float64}
    ys::Vector{Float64}
    zs::Vector{Float64}
    vxs::Vector{Float64}
    vys::Vector{Float64}
    vzs::Vector{Float64}
    energy::Vector{Float64}
    bmag::Vector{Float64}
    gc_ts::Vector{Float64}
    gc_xs::Vector{Float64}
    gc_ys::Vector{Float64}
    gc_zs::Vector{Float64}
    length_unit::String
    length_scale::Float64
    energy_unit::String
    b_unit::String
    rel_energy_err::Float64
    t_gyro::Float64
    t_requested::Float64
    t_simulated::Float64
    dt_used::Float64
    time_capped::Bool
    solve_ms::Float64
    bounds_min::SVector{3, Float64}
    bounds_max::SVector{3, Float64}
    has_gc::Bool
end

function TrajectoryData()
    return TrajectoryData(
        Float64[], Float64[], Float64[], Float64[],
        Float64[], Float64[], Float64[],
        Float64[], Float64[],
        Float64[], Float64[], Float64[], Float64[],
        "Re", 1.0, "MeV", "uT",
        0.0, 0.0, 0.0, 0.0, 0.0, false, 0.0,
        SA[-1.0, -1.0, -1.0], SA[1.0, 1.0, 1.0],
        false,
    )
end

@inline function _energy_to_proper_speed(ek_ev::Float64, p)::Tuple{Float64, Float64}
    dgamma = ek_ev * abs(p.q) / (p.m * TestParticle.c^2)
    gamma0 = 1.0 + dgamma
    u_mag = TestParticle.c * sqrt(max(0.0, dgamma * (dgamma + 2.0)))
    return gamma0, u_mag
end

function _plan_time_grid(
        t_req::Float64,
        dt_max::Float64;
        min_nt::Int64 = Int64(200),
        max_nt::Int64 = Int64(50_000),
        max_pts::Int64 = Int64(1600),
    )
    nt_req = max(min_nt, ceil(Int64, abs(t_req) / dt_max))
    if nt_req <= max_nt
        nt = nt_req
        dt = t_req / Float64(nt)
        t_eff = t_req
        capped = false
    else
        nt = max_nt
        dt = dt_max
        t_eff = Float64(nt) * dt
        capped = true
    end
    stride = max(Int64(1), cld(nt, max_pts - Int64(1)))
    return (; nt, dt, t_eff, stride, capped)
end

@inline _static_field(f::F) where {F} = TestParticle.Field{false, F}(f)

function _selected_boris_alg(solver::Int32)
    if solver == Int32(SOLVER_MB4)
        return BorisPushers.MultistepBoris4(; n = 2)
    elseif solver == Int32(SOLVER_MB6)
        return BorisPushers.MultistepBoris6(; n = 4)
    else
        return BorisPushers.Boris()
    end
end

function _solve_boris(prob, solver::Int32, dt::Float64, stride::Int64)
    alg = _selected_boris_alg(solver)
    if stride > Int64(1)
        return solve(prob, alg; dt = dt, saveat = Float64(stride) * abs(dt))
    end
    return solve(prob, alg; dt = dt)
end

function _trace_gc_rk4!(
        data::TrajectoryData,
        u0::SVector{6, Float64},
        p,
        t_end::Float64,
        dt_target::Float64,
        length_scale::Float64;
        relativistic::Bool = false,
        min_nt::Int64 = Int64(150),
        max_nt::Int64 = Int64(20_000),
        max_pts::Int64 = Int64(800),
    )::Nothing
    y = if relativistic
        TestParticle.full_to_gc(u0, p; model = RelativisticGuidingCenter())
    else
        TestParticle.full_to_gc(u0, p)
    end
    nt = clamp(ceil(Int64, abs(t_end) / dt_target), min_nt, max_nt)
    dt = t_end / Float64(nt)
    stride = max(Int64(1), cld(nt, max_pts - Int64(1)))

    empty!(data.gc_ts)
    empty!(data.gc_xs)
    empty!(data.gc_ys)
    empty!(data.gc_zs)

    push!(data.gc_ts, 0.0)
    push!(data.gc_xs, y[1] * length_scale)
    push!(data.gc_ys, y[2] * length_scale)
    push!(data.gc_zs, y[3] * length_scale)

    for it in Int64(1):nt
        t = Float64(it - Int64(1)) * dt
        if relativistic
            k1 = TestParticle.trace_gc_relativistic(y, p, t)
            k2 = TestParticle.trace_gc_relativistic(y + 0.5 * dt * k1, p, t + 0.5 * dt)
            k3 = TestParticle.trace_gc_relativistic(y + 0.5 * dt * k2, p, t + 0.5 * dt)
            k4 = TestParticle.trace_gc_relativistic(y + dt * k3, p, t + dt)
        else
            k1 = TestParticle.trace_gc(y, p, t)
            k2 = TestParticle.trace_gc(y + 0.5 * dt * k1, p, t + 0.5 * dt)
            k3 = TestParticle.trace_gc(y + 0.5 * dt * k2, p, t + 0.5 * dt)
            k4 = TestParticle.trace_gc(y + dt * k3, p, t + dt)
        end
        y = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if rem(it, stride) == Int64(0) || it == nt
            push!(data.gc_ts, Float64(it) * dt)
            push!(data.gc_xs, y[1] * length_scale)
            push!(data.gc_ys, y[2] * length_scale)
            push!(data.gc_zs, y[3] * length_scale)
        end
    end
    data.has_gc = true
    return nothing
end

function _populate_common!(
        data::TrajectoryData,
        sol,
        bfunc,
        efield_const::SVector{3, Float64},
        p,
        length_scale::Float64,
        energy_scale::Float64,
        b_scale::Float64;
        relativistic::Bool = false,
    )::Nothing
    ts = sol.t
    us = sol.u
    n = length(ts)

    resize!(data.ts, n)
    resize!(data.xs, n)
    resize!(data.ys, n)
    resize!(data.zs, n)
    resize!(data.vxs, n)
    resize!(data.vys, n)
    resize!(data.vzs, n)
    resize!(data.energy, n)
    resize!(data.bmag, n)

    min_x = Inf; min_y = Inf; min_z = Inf
    max_x = -Inf; max_y = -Inf; max_z = -Inf
    e0_tot = 0.0
    e_max_err = 0.0
    inv_c2 = inv(TestParticle.c^2)

    @inbounds for i in 1:n
        ui = us[i]
        r = SA[ui[1], ui[2], ui[3]]
        u_vec = SA[ui[4], ui[5], ui[6]]
        xs_d = r[1] * length_scale
        ys_d = r[2] * length_scale
        zs_d = r[3] * length_scale

        if relativistic
            u2 = u_vec[1]^2 + u_vec[2]^2 + u_vec[3]^2
            gamma = sqrt(1.0 + u2 * inv_c2)
            v = u_vec / gamma
            ke_j = p.m * u2 / (gamma + 1.0)
        else
            v = u_vec
            ke_j = 0.5 * p.m * (v[1]^2 + v[2]^2 + v[3]^2)
        end

        data.ts[i] = ts[i]
        data.xs[i] = xs_d
        data.ys[i] = ys_d
        data.zs[i] = zs_d
        data.vxs[i] = v[1]
        data.vys[i] = v[2]
        data.vzs[i] = v[3]

        data.energy[i] = ke_j * energy_scale
        data.bmag[i] = norm(bfunc(r)) * b_scale

        e_tot = ke_j - p.q * (
            efield_const[1] * r[1] +
                efield_const[2] * r[2] +
                efield_const[3] * r[3]
        )
        if i == 1
            e0_tot = e_tot
        else
            denom = max(abs(e0_tot), 1.0e-30)
            err = abs(e_tot - e0_tot) / denom
            err > e_max_err && (e_max_err = err)
        end

        xs_d < min_x && (min_x = xs_d)
        ys_d < min_y && (min_y = ys_d)
        zs_d < min_z && (min_z = zs_d)
        xs_d > max_x && (max_x = xs_d)
        ys_d > max_y && (max_y = ys_d)
        zs_d > max_z && (max_z = zs_d)
    end

    data.rel_energy_err = e_max_err
    data.bounds_min = SA[min_x, min_y, min_z]
    data.bounds_max = SA[max_x, max_y, max_z]
    return nothing
end

function _expand_bounds_for_gc!(data::TrajectoryData)::Nothing
    !data.has_gc && return nothing
    min_x, min_y, min_z = data.bounds_min
    max_x, max_y, max_z = data.bounds_max
    @inbounds for i in eachindex(data.gc_xs)
        gx, gy, gz = data.gc_xs[i], data.gc_ys[i], data.gc_zs[i]
        gx < min_x && (min_x = gx)
        gy < min_y && (min_y = gy)
        gz < min_z && (min_z = gz)
        gx > max_x && (max_x = gx)
        gy > max_y && (max_y = gy)
        gz > max_z && (max_z = gz)
    end
    data.bounds_min = SA[min_x, min_y, min_z]
    data.bounds_max = SA[max_x, max_y, max_z]
    return nothing
end

function run_simulation!(data::TrajectoryData, params::SimParams)::Nothing
    t0_ns = time_ns()
    scen = params.scenario
    species = params.species == Int32(2) ? TestParticle.Electron : TestParticle.Proton

    if scen == Int32(SCENARIO_DIPOLE)
        ek_mev = clamp(params.p1, 5.0, 100.0)
        pitch_deg = clamp(params.p2, 15.0, 85.0)
        l_shell = clamp(params.p3, 1.8, 4.0)
        t_end = clamp(params.p4, 0.5, 20.0)

        bfunc = DipoleBField()
        p = TestParticle.prepare(; B = _static_field(bfunc), species = species)
        gamma0, u_mag = _energy_to_proper_speed(ek_mev * 1.0e6, p)
        alpha = pitch_deg * (Float64(pi) / 180.0)
        r0 = TestParticle.sph2cart(l_shell * TestParticle.Rₑ, Float64(pi) / 2.0, 0.0)
        u_vec = TestParticle.sph2cart(u_mag, alpha, 0.0)
        u0 = SA[r0[1], r0[2], r0[3], u_vec[1], u_vec[2], u_vec[3]]

        b_eq = norm(bfunc(r0))
        t_gyro = 2.0 * Float64(pi) * gamma0 / (abs(p.q2m) * b_eq)
        t_gyro_min = t_gyro * sin(alpha)^2
        dt_max = t_gyro_min / 25.0
        grid = _plan_time_grid(
            t_end, dt_max;
            min_nt = Int64(200), max_nt = Int64(50_000), max_pts = Int64(1600),
        )

        prob = TraceProblem{RelativisticOrbit}(u0, (0.0, grid.t_eff), p)
        sol = _solve_boris(prob, params.solver, grid.dt, grid.stride)

        inv_re = inv(TestParticle.Rₑ)
        data.length_unit = "Re"
        data.length_scale = inv_re
        data.energy_unit = "MeV"
        data.b_unit = "uT"
        data.t_gyro = t_gyro
        data.t_requested = t_end
        data.t_simulated = grid.t_eff
        data.dt_used = grid.dt
        data.time_capped = grid.capped

        energy_scale = inv(1.0e6 * abs(p.q))
        _populate_common!(
            data, sol, bfunc, SA[0.0, 0.0, 0.0], p, inv_re, energy_scale, 1.0e6;
            relativistic = true,
        )

        if params.show_gc
            gc_dt = min(0.005, max(grid.t_eff / 300.0, 1.0e-5))
            _trace_gc_rk4!(
                data, u0, p, grid.t_eff, gc_dt, inv_re; relativistic = true
            )
        else
            data.has_gc = false
        end

        lim = max(2.2, l_shell + 0.35)
        lim_z = max(1.0, 0.65 * l_shell)
        data.bounds_min = SA[
            min(data.bounds_min[1], -lim),
            min(data.bounds_min[2], -lim),
            min(data.bounds_min[3], -lim_z),
        ]
        data.bounds_max = SA[
            max(data.bounds_max[1], lim),
            max(data.bounds_max[2], lim),
            max(data.bounds_max[3], lim_z),
        ]
    elseif scen == Int32(SCENARIO_EXB)
        ex_nv = clamp(params.p1, 0.0, 8.0)
        bz_nt = clamp(params.p2, 5.0, 25.0)
        vy0 = clamp(params.p3, 0.0, 2.0)
        t_end = clamp(params.p4, 5.0, 80.0)

        e0 = SA[ex_nv * 1.0e-9, 0.0, 0.0]
        b0 = SA[0.0, 0.0, bz_nt * 1.0e-9]
        efunc = ConstVecField(e0)
        bfunc = ConstVecField(b0)
        p = TestParticle.prepare(;
            E = _static_field(efunc), B = _static_field(bfunc),
            species = species
        )

        r0 = SA[1.0, 0.0, 0.0]
        v0 = SA[0.0, vy0, 0.15]
        u0 = SA[r0[1], r0[2], r0[3], v0[1], v0[2], v0[3]]

        b_mag = norm(b0)
        t_gyro = 2.0 * Float64(pi) / (abs(p.q2m) * b_mag)
        dt_max = min(0.05, t_gyro / 40.0)
        grid = _plan_time_grid(
            t_end, dt_max;
            min_nt = Int64(200), max_nt = Int64(50_000), max_pts = Int64(1000),
        )

        prob = TraceProblem(u0, (0.0, grid.t_eff), p)
        sol = _solve_boris(prob, params.solver, grid.dt, grid.stride)

        data.length_unit = "m"
        data.length_scale = 1.0
        data.energy_unit = "neV"
        data.b_unit = "nT"
        data.t_gyro = t_gyro
        data.t_requested = t_end
        data.t_simulated = grid.t_eff
        data.dt_used = grid.dt
        data.time_capped = grid.capped

        energy_scale = 1.0e9 / abs(p.q)
        _populate_common!(data, sol, bfunc, e0, p, 1.0, energy_scale, 1.0e9)

        if params.show_gc
            xgc0 = TestParticle.get_gc(u0, p; use_vE = true)
            bhat = b0 / b_mag
            v_gc = (e0 × b0) / (b_mag * b_mag) + (v0 ⋅ bhat) * bhat
            n = length(data.ts)
            resize!(data.gc_ts, n)
            resize!(data.gc_xs, n)
            resize!(data.gc_ys, n)
            resize!(data.gc_zs, n)
            @inbounds for i in 1:n
                t = data.ts[i]
                data.gc_ts[i] = t
                data.gc_xs[i] = xgc0[1] + v_gc[1] * t
                data.gc_ys[i] = xgc0[2] + v_gc[2] * t
                data.gc_zs[i] = xgc0[3] + v_gc[3] * t
            end
            data.has_gc = true
            _expand_bounds_for_gc!(data)
        else
            data.has_gc = false
        end
    elseif scen == Int32(SCENARIO_XLINE)
        ek0_kev = clamp(params.p1, 0.2, 10.0)
        ey_mv = clamp(params.p2, 0.0, 0.5)
        bn_nt = clamp(params.p3, 0.2, 4.0)
        t_end = clamp(params.p4, 5.0, 120.0)

        l_m = 0.5 * TestParticle.Rₑ
        bfunc = XLineBField(20.0e-9, bn_nt * 1.0e-9, l_m)
        e0 = SA[0.0, ey_mv * 1.0e-3, 0.0]
        efunc = ConstVecField(e0)
        p = TestParticle.prepare(;
            E = _static_field(efunc), B = _static_field(bfunc),
            species = species
        )

        gamma0, u_mag = _energy_to_proper_speed(ek0_kev * 1.0e3, p)
        r0 = SA[-TestParticle.Rₑ, 0.0, 0.1 * TestParticle.Rₑ]
        u0 = SA[r0[1], r0[2], r0[3], u_mag, 0.0, 0.0]

        b_local = max(norm(bfunc(r0)), 1.0e-12)
        t_gyro = 2.0 * Float64(pi) * gamma0 / (abs(p.q2m) * b_local)
        b_ref = max(b_local, hypot(20.0e-9, bn_nt * 1.0e-9))
        dt_max = 2.0 * Float64(pi) * gamma0 / (abs(p.q2m) * b_ref) / 25.0
        grid = _plan_time_grid(
            t_end, dt_max;
            min_nt = Int64(250), max_nt = Int64(50_000), max_pts = Int64(1200),
        )

        prob = TraceProblem{RelativisticOrbit}(u0, (0.0, grid.t_eff), p)
        sol = _solve_boris(prob, params.solver, grid.dt, grid.stride)

        inv_re = inv(TestParticle.Rₑ)
        data.length_unit = "Re"
        data.length_scale = inv_re
        data.energy_unit = "keV"
        data.b_unit = "nT"
        data.t_gyro = t_gyro
        data.t_requested = t_end
        data.t_simulated = grid.t_eff
        data.dt_used = grid.dt
        data.time_capped = grid.capped

        energy_scale = inv(1.0e3 * abs(p.q))
        _populate_common!(
            data, sol, bfunc, e0, p, inv_re, energy_scale, 1.0e9;
            relativistic = true,
        )
        data.has_gc = false
    else
        b0_nt = clamp(params.p1, 5.0, 25.0)
        vy0 = clamp(params.p2, 0.2, 2.0)
        vz0 = clamp(params.p3, 0.0, 1.0)
        t_end = clamp(params.p4, 5.0, 80.0)

        bfunc = CurvedBField(b0_nt * 1.0e-9)
        p = TestParticle.prepare(; B = _static_field(bfunc), species = species)

        r0 = SA[1.0, 0.0, 0.0]
        v0 = SA[0.0, vy0, vz0]
        u0 = SA[r0[1], r0[2], r0[3], v0[1], v0[2], v0[3]]

        b_mag = norm(bfunc(r0))
        t_gyro = 2.0 * Float64(pi) / (abs(p.q2m) * b_mag)
        dt_max = min(0.05, t_gyro / 40.0)
        grid = _plan_time_grid(
            t_end, dt_max;
            min_nt = Int64(200), max_nt = Int64(50_000), max_pts = Int64(1000),
        )

        prob = TraceProblem(u0, (0.0, grid.t_eff), p)
        sol = _solve_boris(prob, params.solver, grid.dt, grid.stride)

        data.length_unit = "m"
        data.length_scale = 1.0
        data.energy_unit = "neV"
        data.b_unit = "nT"
        data.t_gyro = t_gyro
        data.t_requested = t_end
        data.t_simulated = grid.t_eff
        data.dt_used = grid.dt
        data.time_capped = grid.capped

        energy_scale = 1.0e9 / abs(p.q)
        _populate_common!(data, sol, bfunc, SA[0.0, 0.0, 0.0], p, 1.0, energy_scale, 1.0e9)

        if params.show_gc
            gc_dt = min(0.05, max(grid.t_eff / 200.0, 1.0e-5))
            _trace_gc_rk4!(
                data, u0, p, grid.t_eff, gc_dt, 1.0;
                max_nt = Int64(1200), max_pts = Int64(600),
            )
            _expand_bounds_for_gc!(data)
        else
            data.has_gc = false
        end
    end

    data.solve_ms = Float64(time_ns() - t0_ns) / 1.0e6
    return nothing
end
