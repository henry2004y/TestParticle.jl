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

@enum SetupMode::Int32 begin
    SETUP_PRESET = Int32(1)
    SETUP_CUSTOM = Int32(2)
end

@enum ICMode::Int32 begin
    IC_CARTESIAN = Int32(1)
    IC_PITCH_ENERGY = Int32(2)
end

@enum BoundaryKind::Int32 begin
    BC_OPEN = Int32(1)
    BC_ABSORBING_BOX = Int32(2)
    BC_REFLECTING_BOX = Int32(3)
    BC_PERIODIC_BOX = Int32(4)
    BC_ABSORBING_SPHERE = Int32(5)
    BC_ABSORBING_SHELL = Int32(6)
end

const SCENARIO_NAMES = String[
    "Earth Dipole",
    "ExB Drift",
    "Reconnection X-Line",
    "Curvature Drift",
]

const SOLVER_NAMES = String["Boris", "MB4", "MB6"]
const SPECIES_NAMES = String["Proton", "Electron"]
const SETUP_MODE_NAMES = String["Preset", "Custom"]
const IC_MODE_NAMES = String["Cartesian", "Pitch/Energy"]
const MODEL_NAMES = String["FullOrbit", "Relativistic"]
const CUSTOM_SPECIES_NAMES = String["Proton", "Electron", "Positron", "Custom"]
const BOUNDARY_NAMES = String[
    "Open",
    "Absorbing Box",
    "Reflecting Box",
    "Periodic Box",
    "Absorbing Sphere",
    "Absorbing Shell",
]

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

mutable struct CustomConfig
    relativistic::Bool
    ic_mode::Int32
    x0::Float64
    y0::Float64
    z0::Float64
    vx0::Float64
    vy0::Float64
    vz0::Float64
    ek_ev::Float64
    pitch_deg::Float64
    azim_deg::Float64
    species_idx::Int32
    q_c::Float64
    m_kg::Float64
    t_end::Float64
    steps_per_gyro::Int32
    max_nt::Int64
end

function CustomConfig()
    return CustomConfig(
        false,
        Int32(IC_CARTESIAN),
        1.0,
        0.0,
        0.0,
        0.0,
        1.0,
        0.15,
        1000.0,
        45.0,
        0.0,
        Int32(1),
        TestParticle.Proton.q,
        TestParticle.Proton.m,
        40.0,
        Int32(40),
        Int64(50_000),
    )
end

mutable struct BoundaryConfig
    kind::Int32
    lo::SVector{3, Float64}
    hi::SVector{3, Float64}
    r_min::Float64
    r_max::Float64
    show_wireframe::Bool
end

function BoundaryConfig()
    return BoundaryConfig(
        Int32(BC_OPEN),
        SA[-4.0, -4.0, -4.0],
        SA[4.0, 4.0, 4.0],
        1.0,
        4.0,
        true,
    )
end

function copy_boundary(bc::BoundaryConfig)::BoundaryConfig
    return BoundaryConfig(bc.kind, bc.lo, bc.hi, bc.r_min, bc.r_max, bc.show_wireframe)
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
    periodic_breaks::Vector{Bool}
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
    has_energy_err::Bool
    exit_fate::TestParticle.ExitFate
    boundary_snap::BoundaryConfig
    error_msg::String
end

function TrajectoryData()
    return TrajectoryData(
        Float64[], Float64[], Float64[], Float64[],
        Float64[], Float64[], Float64[],
        Float64[], Float64[],
        Float64[], Float64[], Float64[], Float64[],
        Bool[],
        "Re", 1.0, "MeV", "uT",
        0.0, 0.0, 0.0, 0.0, 0.0, false, 0.0,
        SA[-1.0, -1.0, -1.0], SA[1.0, 1.0, 1.0],
        false,
        true,
        TestParticle.FATE_ACTIVE,
        BoundaryConfig(),
        "",
    )
end

@inline function _energy_to_proper_speed(ek_ev::Float64, p)::Tuple{Float64, Float64}
    dgamma = ek_ev * TestParticle.eV / (p.m * TestParticle.c^2)
    gamma0 = 1.0 + dgamma
    u_mag = TestParticle.c * sqrt(max(0.0, dgamma * (dgamma + 2.0)))
    return gamma0, u_mag
end

function _clamped_step_count(
        t_req::Float64, dt_target::Float64, min_nt::Int64, max_nt::Int64,
    )::Int64
    dt_safe = max(abs(dt_target), 1.0e-30)
    steps_f = abs(t_req) / dt_safe
    (!isfinite(steps_f) || steps_f >= Float64(max_nt)) && return max_nt
    return max(min_nt, ceil(Int64, steps_f))
end

function _plan_time_grid(
        t_req::Float64,
        dt_max::Float64;
        min_nt::Int64 = Int64(200),
        max_nt::Int64 = Int64(50_000),
        max_pts::Int64 = Int64(1600),
    )
    dt_safe = max(abs(dt_max), 1.0e-30)
    steps_f = abs(t_req) / dt_safe
    if !isfinite(steps_f) || steps_f >= Float64(max_nt)
        nt = max_nt
        dt = dt_safe
        t_eff = Float64(nt) * dt
        capped = true
    else
        nt = max(min_nt, ceil(Int64, steps_f))
        dt = t_req / Float64(nt)
        t_eff = t_req
        capped = false
    end
    stride = max(Int64(1), cld(nt, max_pts - Int64(1)))
    return (; nt, dt, t_eff, stride, capped)
end

@inline _static_field(f::F) where {F} = TestParticle.Field{false, F}(f)

@inline _eval_vec3(::TestParticle.ZeroField, r, t) = SA[0.0, 0.0, 0.0]
@inline _eval_vec3(f, r, t) = SVector{3, Float64}(f(r, t))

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

function build_boundary(
        bc::BoundaryConfig, unit_to_si::Float64 = 1.0,
    )::TestParticle.AbstractBoundary
    k = bc.kind
    k == Int32(BC_OPEN) && return TestParticle.OpenBoundary()
    if k in (
            Int32(BC_ABSORBING_BOX),
            Int32(BC_REFLECTING_BOX),
            Int32(BC_PERIODIC_BOX),
        )
        lo_si = bc.lo * unit_to_si
        hi_si = bc.hi * unit_to_si
        all(hi_si .> lo_si) ||
            throw(ArgumentError("Box boundary requires hi > lo on all axes."))
        if k == Int32(BC_ABSORBING_BOX)
            return TestParticle.AbsorbingBox(lo_si, hi_si)
        elseif k == Int32(BC_REFLECTING_BOX)
            return TestParticle.ReflectingBox(lo_si, hi_si)
        else
            return TestParticle.PeriodicBox(lo_si, hi_si)
        end
    elseif k == Int32(BC_ABSORBING_SPHERE)
        r_si = bc.r_max * unit_to_si
        r_si > 0.0 || throw(ArgumentError("Sphere radius must be positive."))
        return TestParticle.AbsorbingSphere(r_si)
    elseif k == Int32(BC_ABSORBING_SHELL)
        r_in = bc.r_min * unit_to_si
        r_out = bc.r_max * unit_to_si
        (r_in >= 0.0 && r_out > r_in) ||
            throw(ArgumentError("Shell requires 0 <= r_min < r_max."))
        return TestParticle.AbsorbingShell(r_in, r_out)
    end
    return TestParticle.OpenBoundary()
end

struct _FateTracker{B <: TestParticle.AbstractBoundary}
    boundary::B
    fate::Base.RefValue{TestParticle.ExitFate}
end

@inline function (ft::_FateTracker)(u, p, t)::Bool
    r = SA[u[1], u[2], u[3]]
    f = TestParticle.boundary_fate(r, ft.boundary)
    if f != TestParticle.FATE_ACTIVE
        ft.fate[] = f
        return true
    end
    return false
end

@noinline function _solve_open_saveat(prob, alg, dt::Float64, save_dt::Float64)
    sol = solve(prob, alg; dt = dt, saveat = save_dt)
    ts = Vector{Float64}(sol.t)
    us = SVector{6, Float64}[SVector{6, Float64}(u) for u in sol.u]
    breaks = fill(false, length(ts))
    return ts, us, breaks, TestParticle.FATE_ACTIVE
end

@noinline function _solve_open_all(prob, alg, dt::Float64)
    sol = solve(prob, alg; dt = dt)
    ts = Vector{Float64}(sol.t)
    us = SVector{6, Float64}[SVector{6, Float64}(u) for u in sol.u]
    breaks = fill(false, length(ts))
    return ts, us, breaks, TestParticle.FATE_ACTIVE
end

@noinline function _solve_abs_saveat(
        prob, alg, dt::Float64, save_dt::Float64, boundary,
    )
    tracker = _FateTracker(boundary, Ref(TestParticle.FATE_ACTIVE))
    sol = solve(prob, alg; dt = dt, saveat = save_dt, isoutside = tracker)
    ts = Vector{Float64}(sol.t)
    us = SVector{6, Float64}[SVector{6, Float64}(u) for u in sol.u]
    breaks = fill(false, length(ts))
    return ts, us, breaks, tracker.fate[]
end

@noinline function _solve_abs_all(prob, alg, dt::Float64, boundary)
    tracker = _FateTracker(boundary, Ref(TestParticle.FATE_ACTIVE))
    sol = solve(prob, alg; dt = dt, isoutside = tracker)
    ts = Vector{Float64}(sol.t)
    us = SVector{6, Float64}[SVector{6, Float64}(u) for u in sol.u]
    breaks = fill(false, length(ts))
    return ts, us, breaks, tracker.fate[]
end

@noinline function _solve_abs_concrete(
        prob, alg, dt::Float64, stride::Int64, boundary,
    )
    u0 = SVector{6, Float64}(prob.u0)
    r0 = SA[u0[1], u0[2], u0[3]]
    if TestParticle.is_outside(r0, boundary)
        return Float64[0.0], SVector{6, Float64}[u0], Bool[false],
            TestParticle.boundary_fate(r0, boundary)
    end
    if stride > Int64(1)
        return Base.invokelatest(
            _solve_abs_saveat, prob, alg, dt, Float64(stride) * abs(dt), boundary,
        )
    end
    return Base.invokelatest(_solve_abs_all, prob, alg, dt, boundary)
end

@noinline function _solve_box_concrete(
        p_step,
        u0::SVector{6, Float64},
        alg,
        dt::Float64,
        nt::Int64,
        stride::Int64,
        boundary,
    )
    r = SA[u0[1], u0[2], u0[3]]
    u_vel = SA[u0[4], u0[5], u0[6]]
    r, u_vel, _ = TestParticle.apply_boundary(r, u_vel, boundary)

    nsave_est = fld(nt, stride) + Int64(2)
    ts = Float64[]
    us = SVector{6, Float64}[]
    breaks = Bool[]
    sizehint!(ts, nsave_est)
    sizehint!(us, nsave_est)
    sizehint!(breaks, nsave_est)

    push!(ts, 0.0)
    push!(us, SA[r[1], r[2], r[3], u_vel[1], u_vel[2], u_vel[3]])
    push!(breaks, false)

    u_half = BorisPushers.update_velocity_half(u_vel, r, dt, 0.0, p_step, alg)
    if !all(isfinite, u_half)
        push!(ts, 0.0)
        push!(us, SA[r[1], r[2], r[3], u_half[1], u_half[2], u_half[3]])
        push!(breaks, false)
        return ts, us, breaks, TestParticle.FATE_ACTIVE
    end

    wrapped_since_save = false
    for it in Int64(1):nt
        t_vel = Float64(it - Int64(1)) * dt
        r_raw, u_half_new = BorisPushers.advance_boris(
            u_half, r, dt, t_vel, p_step, alg,
        )
        if !(all(isfinite, r_raw) && all(isfinite, u_half_new))
            push!(ts, Float64(it) * dt)
            push!(
                us,
                SA[
                    r_raw[1], r_raw[2], r_raw[3],
                    u_half_new[1], u_half_new[2], u_half_new[3],
                ],
            )
            push!(breaks, false)
            break
        end
        r_bc, u_bc, _ = TestParticle.apply_boundary(r_raw, u_half_new, boundary)
        if boundary isa TestParticle.PeriodicBox && r_bc != r_raw
            wrapped_since_save = true
        end
        if rem(it, stride) == Int64(0) || it == nt
            t_cur = Float64(it) * dt
            u_save = BorisPushers.update_velocity_node(
                u_bc, r_bc, dt, t_cur, p_step, alg,
            )
            push!(ts, t_cur)
            push!(us, SA[r_bc[1], r_bc[2], r_bc[3], u_save[1], u_save[2], u_save[3]])
            push!(breaks, wrapped_since_save)
            wrapped_since_save = false
            all(isfinite, u_save) || break
        end
        r = r_bc
        u_half = u_bc
    end

    return ts, us, breaks, TestParticle.FATE_ACTIVE
end

@noinline function _dispatch_boundary_solve(
        prob,
        solver::Int32,
        dt::Float64,
        nt::Int64,
        stride::Int64,
        bc::BoundaryConfig,
        unit_to_si::Float64,
        relativistic::Bool,
    )
    k = bc.kind
    alg = _selected_boris_alg(solver)
    if k == Int32(BC_ABSORBING_BOX)
        lo_si = bc.lo * unit_to_si
        hi_si = bc.hi * unit_to_si
        all(hi_si .> lo_si) ||
            throw(ArgumentError("Box boundary requires hi > lo on all axes."))
        return _solve_abs_concrete(
            prob, alg, dt, stride, TestParticle.AbsorbingBox(lo_si, hi_si),
        )
    elseif k == Int32(BC_REFLECTING_BOX) || k == Int32(BC_PERIODIC_BOX)
        lo_si = bc.lo * unit_to_si
        hi_si = bc.hi * unit_to_si
        all(hi_si .> lo_si) ||
            throw(ArgumentError("Box boundary requires hi > lo on all axes."))
        box = k == Int32(BC_REFLECTING_BOX) ?
            TestParticle.ReflectingBox(lo_si, hi_si) :
            TestParticle.PeriodicBox(lo_si, hi_si)
        p = prob.p
        p_step = relativistic ?
            (; q2m = p.q2m, E = p.E, B = p.B, c = TestParticle.c) :
            (; q2m = p.q2m, E = p.E, B = p.B, c = nothing)
        u0 = SVector{6, Float64}(prob.u0)
        return Base.invokelatest(
            _solve_box_concrete, p_step, u0, alg, dt, nt, stride, box,
        )
    elseif k == Int32(BC_ABSORBING_SPHERE)
        r_si = bc.r_max * unit_to_si
        r_si > 0.0 || throw(ArgumentError("Sphere radius must be positive."))
        return _solve_abs_concrete(
            prob, alg, dt, stride, TestParticle.AbsorbingSphere(r_si),
        )
    elseif k == Int32(BC_ABSORBING_SHELL)
        r_in = bc.r_min * unit_to_si
        r_out = bc.r_max * unit_to_si
        (r_in >= 0.0 && r_out > r_in) ||
            throw(ArgumentError("Shell requires 0 <= r_min < r_max."))
        return _solve_abs_concrete(
            prob, alg, dt, stride, TestParticle.AbsorbingShell(r_in, r_out),
        )
    end
    if stride > Int64(1)
        return Base.invokelatest(
            _solve_open_saveat, prob, alg, dt, Float64(stride) * abs(dt),
        )
    end
    return Base.invokelatest(_solve_open_all, prob, alg, dt)
end

@noinline function _trace_gc_rk4_nonrel!(
        data::TrajectoryData,
        u0::SVector{6, Float64},
        p,
        t_end::Float64,
        dt_target::Float64,
        length_scale::Float64,
        min_nt::Int64,
        max_nt::Int64,
        max_pts::Int64,
    )::Nothing
    y = TestParticle.full_to_gc(u0, p)
    if !all(isfinite, y)
        data.has_gc = false
        return nothing
    end
    nt = _clamped_step_count(t_end, dt_target, min_nt, max_nt)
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
        k1 = TestParticle.trace_gc(y, p, t)
        k2 = TestParticle.trace_gc(y + 0.5 * dt * k1, p, t + 0.5 * dt)
        k3 = TestParticle.trace_gc(y + 0.5 * dt * k2, p, t + 0.5 * dt)
        k4 = TestParticle.trace_gc(y + dt * k3, p, t + dt)
        y = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        all(isfinite, y) || break
        if rem(it, stride) == Int64(0) || it == nt
            push!(data.gc_ts, Float64(it) * dt)
            push!(data.gc_xs, y[1] * length_scale)
            push!(data.gc_ys, y[2] * length_scale)
            push!(data.gc_zs, y[3] * length_scale)
        end
    end
    data.has_gc = length(data.gc_ts) >= 2
    return nothing
end

@noinline function _trace_gc_rk4_rel!(
        data::TrajectoryData,
        u0::SVector{6, Float64},
        p,
        t_end::Float64,
        dt_target::Float64,
        length_scale::Float64,
        min_nt::Int64,
        max_nt::Int64,
        max_pts::Int64,
    )::Nothing
    y = TestParticle.full_to_gc(u0, p; model = RelativisticGuidingCenter())
    if !all(isfinite, y)
        data.has_gc = false
        return nothing
    end
    nt = _clamped_step_count(t_end, dt_target, min_nt, max_nt)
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
        k1 = TestParticle.trace_gc_relativistic(y, p, t)
        k2 = TestParticle.trace_gc_relativistic(y + 0.5 * dt * k1, p, t + 0.5 * dt)
        k3 = TestParticle.trace_gc_relativistic(y + 0.5 * dt * k2, p, t + 0.5 * dt)
        k4 = TestParticle.trace_gc_relativistic(y + dt * k3, p, t + dt)
        y = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        all(isfinite, y) || break
        if rem(it, stride) == Int64(0) || it == nt
            push!(data.gc_ts, Float64(it) * dt)
            push!(data.gc_xs, y[1] * length_scale)
            push!(data.gc_ys, y[2] * length_scale)
            push!(data.gc_zs, y[3] * length_scale)
        end
    end
    data.has_gc = length(data.gc_ts) >= 2
    return nothing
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
    if relativistic
        return Base.invokelatest(
            _trace_gc_rk4_rel!,
            data, u0, p, t_end, dt_target, length_scale, min_nt, max_nt, max_pts,
        )
    end
    return Base.invokelatest(
        _trace_gc_rk4_nonrel!,
        data, u0, p, t_end, dt_target, length_scale, min_nt, max_nt, max_pts,
    )
end

function _validate_finite_trajectory!(
        data::TrajectoryData,
        ts::Vector{Float64},
        us::Vector{SVector{6, Float64}},
    )::Bool
    if isempty(ts) || isempty(us)
        data.error_msg = "Simulation produced no trajectory samples."
        return false
    end
    @inbounds for i in eachindex(ts, us)
        if !(isfinite(ts[i]) && all(isfinite, us[i]))
            t_str = isfinite(ts[i]) ? string(round(ts[i]; sigdigits = 4)) : "NaN/Inf"
            data.error_msg =
                "Simulation produced non-finite state (NaN/Inf) at t = $t_str s."
            return false
        end
    end
    return true
end

function _populate_common!(
        data::TrajectoryData,
        ts::Vector{Float64},
        us::Vector{SVector{6, Float64}},
        breaks::Vector{Bool},
        bfunc,
        efield_const::SVector{3, Float64},
        p,
        length_scale::Float64,
        energy_scale::Float64,
        b_scale::Float64;
        relativistic::Bool = false,
        compute_energy_err::Bool = true,
    )::Nothing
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
    resize!(data.periodic_breaks, n)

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
        data.periodic_breaks[i] = i <= length(breaks) ? breaks[i] : false

        data.energy[i] = ke_j * energy_scale
        b_vec = _eval_vec3(bfunc, r, ts[i])
        b_n = norm(b_vec)
        data.bmag[i] = isfinite(b_n) ? b_n * b_scale : 0.0

        if compute_energy_err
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
        end

        xs_d < min_x && (min_x = xs_d)
        ys_d < min_y && (min_y = ys_d)
        zs_d < min_z && (min_z = zs_d)
        xs_d > max_x && (max_x = xs_d)
        ys_d > max_y && (max_y = ys_d)
        zs_d > max_z && (max_z = zs_d)
    end

    data.has_energy_err = compute_energy_err
    data.rel_energy_err = compute_energy_err ? e_max_err : NaN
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

function _expand_bounds_for_boundary!(
        data::TrajectoryData, bc::BoundaryConfig,
    )::Nothing
    (bc.kind == Int32(BC_OPEN) || !bc.show_wireframe) && return nothing
    min_x, min_y, min_z = data.bounds_min
    max_x, max_y, max_z = data.bounds_max
    if bc.kind in (
            Int32(BC_ABSORBING_BOX),
            Int32(BC_REFLECTING_BOX),
            Int32(BC_PERIODIC_BOX),
        )
        min_x = min(min_x, bc.lo[1])
        min_y = min(min_y, bc.lo[2])
        min_z = min(min_z, bc.lo[3])
        max_x = max(max_x, bc.hi[1])
        max_y = max(max_y, bc.hi[2])
        max_z = max(max_z, bc.hi[3])
    else
        rm = bc.r_max
        min_x = min(min_x, -rm)
        min_y = min(min_y, -rm)
        min_z = min(min_z, -rm)
        max_x = max(max_x, rm)
        max_y = max(max_y, rm)
        max_z = max(max_z, rm)
    end
    data.bounds_min = SA[min_x, min_y, min_z]
    data.bounds_max = SA[max_x, max_y, max_z]
    return nothing
end

function _build_preset_eb(scen::Int32, params::SimParams)
    if scen == Int32(SCENARIO_DIPOLE)
        return TestParticle.ZeroField(), _static_field(DipoleBField()),
            SA[0.0, 0.0, 0.0], true
    elseif scen == Int32(SCENARIO_EXB)
        ex_nv = clamp(params.p1, 0.0, 8.0)
        bz_nt = clamp(params.p2, 5.0, 25.0)
        e0 = SA[ex_nv * 1.0e-9, 0.0, 0.0]
        b0 = SA[0.0, 0.0, bz_nt * 1.0e-9]
        return _static_field(ConstVecField(e0)), _static_field(ConstVecField(b0)),
            e0, true
    elseif scen == Int32(SCENARIO_XLINE)
        ey_mv = clamp(params.p2, 0.0, 0.5)
        bn_nt = clamp(params.p3, 0.2, 4.0)
        l_m = 0.5 * TestParticle.Rₑ
        e0 = SA[0.0, ey_mv * 1.0e-3, 0.0]
        return _static_field(ConstVecField(e0)),
            _static_field(XLineBField(20.0e-9, bn_nt * 1.0e-9, l_m)), e0, true
    else
        b0_nt = clamp(params.p1, 5.0, 25.0)
        return TestParticle.ZeroField(),
            _static_field(CurvedBField(b0_nt * 1.0e-9)), SA[0.0, 0.0, 0.0], true
    end
end

function run_simulation!(
        data::TrajectoryData,
        params::SimParams,
        bc::BoundaryConfig = BoundaryConfig(),
    )::Nothing
    t0_ns = time_ns()
    data.error_msg = ""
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
        ts, us, breaks, fate = _dispatch_boundary_solve(
            prob, params.solver, grid.dt, grid.nt, grid.stride, bc, TestParticle.Rₑ, true,
        )
        _validate_finite_trajectory!(data, ts, us) || return nothing

        inv_re = inv(TestParticle.Rₑ)
        data.length_unit = "Re"
        data.length_scale = inv_re
        data.energy_unit = "MeV"
        data.b_unit = "uT"
        data.t_gyro = t_gyro
        data.t_requested = t_end
        data.t_simulated = ts[end]
        data.dt_used = grid.dt
        data.time_capped = grid.capped
        data.exit_fate = fate
        data.boundary_snap = copy_boundary(bc)

        energy_scale = inv(1.0e6 * TestParticle.eV)
        _populate_common!(
            data, ts, us, breaks, p.B, SA[0.0, 0.0, 0.0], p, inv_re, energy_scale, 1.0e6;
            relativistic = true,
        )

        if params.show_gc && bc.kind == Int32(BC_OPEN) && ts[end] > 0.0
            gc_dt = min(0.005, max(ts[end] / 300.0, 1.0e-5))
            _trace_gc_rk4!(
                data, u0, p, ts[end], gc_dt, inv_re; relativistic = true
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
            species = species,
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
        ts, us, breaks, fate = _dispatch_boundary_solve(
            prob, params.solver, grid.dt, grid.nt, grid.stride, bc, 1.0, false,
        )
        _validate_finite_trajectory!(data, ts, us) || return nothing

        data.length_unit = "m"
        data.length_scale = 1.0
        data.energy_unit = "neV"
        data.b_unit = "nT"
        data.t_gyro = t_gyro
        data.t_requested = t_end
        data.t_simulated = ts[end]
        data.dt_used = grid.dt
        data.time_capped = grid.capped
        data.exit_fate = fate
        data.boundary_snap = copy_boundary(bc)

        energy_scale = 1.0e9 / TestParticle.eV
        can_err = !(bc.kind == Int32(BC_PERIODIC_BOX) && any(!iszero, e0))
        _populate_common!(
            data, ts, us, breaks, p.B, e0, p, 1.0, energy_scale, 1.0e9;
            compute_energy_err = can_err,
        )

        if params.show_gc && bc.kind == Int32(BC_OPEN)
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
            species = species,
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
        ts, us, breaks, fate = _dispatch_boundary_solve(
            prob, params.solver, grid.dt, grid.nt, grid.stride, bc, TestParticle.Rₑ, true,
        )
        _validate_finite_trajectory!(data, ts, us) || return nothing

        inv_re = inv(TestParticle.Rₑ)
        data.length_unit = "Re"
        data.length_scale = inv_re
        data.energy_unit = "keV"
        data.b_unit = "nT"
        data.t_gyro = t_gyro
        data.t_requested = t_end
        data.t_simulated = ts[end]
        data.dt_used = grid.dt
        data.time_capped = grid.capped
        data.exit_fate = fate
        data.boundary_snap = copy_boundary(bc)

        energy_scale = inv(1.0e3 * TestParticle.eV)
        can_err = !(bc.kind == Int32(BC_PERIODIC_BOX) && any(!iszero, e0))
        _populate_common!(
            data, ts, us, breaks, p.B, e0, p, inv_re, energy_scale, 1.0e9;
            relativistic = true, compute_energy_err = can_err,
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
        ts, us, breaks, fate = _dispatch_boundary_solve(
            prob, params.solver, grid.dt, grid.nt, grid.stride, bc, 1.0, false,
        )
        _validate_finite_trajectory!(data, ts, us) || return nothing

        data.length_unit = "m"
        data.length_scale = 1.0
        data.energy_unit = "neV"
        data.b_unit = "nT"
        data.t_gyro = t_gyro
        data.t_requested = t_end
        data.t_simulated = ts[end]
        data.dt_used = grid.dt
        data.time_capped = grid.capped
        data.exit_fate = fate
        data.boundary_snap = copy_boundary(bc)

        energy_scale = 1.0e9 / TestParticle.eV
        _populate_common!(
            data, ts, us, breaks, p.B, SA[0.0, 0.0, 0.0], p, 1.0, energy_scale, 1.0e9
        )

        if params.show_gc && bc.kind == Int32(BC_OPEN) && ts[end] > 0.0
            gc_dt = min(0.05, max(ts[end] / 200.0, 1.0e-5))
            _trace_gc_rk4!(
                data, u0, p, ts[end], gc_dt, 1.0;
                max_nt = Int64(1200), max_pts = Int64(600),
            )
            _expand_bounds_for_gc!(data)
        else
            data.has_gc = false
        end
    end

    _expand_bounds_for_boundary!(data, data.boundary_snap)
    data.solve_ms = Float64(time_ns() - t0_ns) / 1.0e6
    return nothing
end

function _resolve_custom_qm(custom::CustomConfig)::Tuple{Float64, Float64}
    idx = custom.species_idx
    idx == Int32(1) && return TestParticle.Proton.q, TestParticle.Proton.m
    idx == Int32(2) && return TestParticle.Electron.q, TestParticle.Electron.m
    idx == Int32(3) && return TestParticle.Positron.q, TestParticle.Positron.m
    q = custom.q_c == 0.0 ? TestParticle.Proton.q : custom.q_c
    m = custom.m_kg > 0.0 ? custom.m_kg : TestParticle.Proton.m
    return q, m
end

function _choose_energy_unit(ke_ev::Float64)::Tuple{String, Float64}
    a = abs(ke_ev)
    a >= 1.0e6 && return "MeV", 1.0e-6
    a >= 1.0e3 && return "keV", 1.0e-3
    a >= 1.0e-2 && return "eV", 1.0
    return "neV", 1.0e9
end

function _choose_b_unit(b_tesla::Float64)::Tuple{String, Float64}
    a = abs(b_tesla)
    a >= 0.1 && return "T", 1.0
    a >= 1.0e-4 && return "mT", 1.0e3
    a >= 1.0e-7 && return "uT", 1.0e6
    return "nT", 1.0e9
end

@noinline function _solve_custom_rel(
        u0::SVector{6, Float64},
        t_eff::Float64,
        p,
        solver::Int32,
        dt::Float64,
        nt::Int64,
        stride::Int64,
        bc::BoundaryConfig,
    )
    prob = TraceProblem{RelativisticOrbit}(u0, (0.0, t_eff), p)
    return _dispatch_boundary_solve(prob, solver, dt, nt, stride, bc, 1.0, true)
end

@noinline function _solve_custom_nonrel(
        u0::SVector{6, Float64},
        t_eff::Float64,
        p,
        solver::Int32,
        dt::Float64,
        nt::Int64,
        stride::Int64,
        bc::BoundaryConfig,
    )
    prob = TraceProblem(u0, (0.0, t_eff), p)
    return _dispatch_boundary_solve(prob, solver, dt, nt, stride, bc, 1.0, false)
end

function reset_custom_defaults!(custom::CustomConfig)::Nothing
    custom.relativistic = false
    custom.ic_mode = Int32(IC_CARTESIAN)
    custom.x0 = 1.0
    custom.y0 = 0.0
    custom.z0 = 0.0
    custom.vx0 = 0.0
    custom.vy0 = 1.0
    custom.vz0 = 0.15
    custom.ek_ev = 1000.0
    custom.pitch_deg = 45.0
    custom.azim_deg = 0.0
    custom.species_idx = Int32(1)
    custom.q_c = TestParticle.Proton.q
    custom.m_kg = TestParticle.Proton.m
    custom.t_end = 40.0
    custom.steps_per_gyro = Int32(40)
    custom.max_nt = Int64(50_000)
    return nothing
end

function sync_custom_from_preset!(custom::CustomConfig, params::SimParams)::Nothing
    scen = params.scenario
    custom.species_idx = params.species == Int32(2) ? Int32(2) : Int32(1)
    sp = custom.species_idx == Int32(2) ? TestParticle.Electron : TestParticle.Proton
    custom.q_c = sp.q
    custom.m_kg = sp.m

    if scen == Int32(SCENARIO_DIPOLE)
        ek_mev = clamp(params.p1, 5.0, 100.0)
        pitch_deg = clamp(params.p2, 15.0, 85.0)
        l_shell = clamp(params.p3, 1.8, 4.0)
        t_end = clamp(params.p4, 0.5, 20.0)
        r0 = TestParticle.sph2cart(l_shell * TestParticle.Rₑ, Float64(pi) / 2.0, 0.0)
        custom.relativistic = true
        custom.ic_mode = Int32(IC_PITCH_ENERGY)
        custom.x0 = r0[1]; custom.y0 = r0[2]; custom.z0 = r0[3]
        custom.ek_ev = ek_mev * 1.0e6
        custom.pitch_deg = pitch_deg
        custom.azim_deg = 0.0
        custom.t_end = t_end
        custom.steps_per_gyro = Int32(25)
    elseif scen == Int32(SCENARIO_EXB)
        vy0 = clamp(params.p3, 0.0, 2.0)
        t_end = clamp(params.p4, 5.0, 80.0)
        custom.relativistic = false
        custom.ic_mode = Int32(IC_CARTESIAN)
        custom.x0 = 1.0; custom.y0 = 0.0; custom.z0 = 0.0
        custom.vx0 = 0.0; custom.vy0 = vy0; custom.vz0 = 0.15
        custom.t_end = t_end
        custom.steps_per_gyro = Int32(40)
    elseif scen == Int32(SCENARIO_XLINE)
        ek0_kev = clamp(params.p1, 0.2, 10.0)
        t_end = clamp(params.p4, 5.0, 120.0)
        ek_j = ek0_kev * 1.0e3 * TestParticle.eV
        dgamma = ek_j / (sp.m * TestParticle.c^2)
        gamma0 = 1.0 + dgamma
        v_mag = TestParticle.c * sqrt(max(0.0, dgamma * (dgamma + 2.0))) / gamma0
        custom.relativistic = true
        custom.ic_mode = Int32(IC_CARTESIAN)
        custom.x0 = -TestParticle.Rₑ; custom.y0 = 0.0; custom.z0 = 0.1 * TestParticle.Rₑ
        custom.vx0 = v_mag; custom.vy0 = 0.0; custom.vz0 = 0.0
        custom.t_end = t_end
        custom.steps_per_gyro = Int32(25)
    else
        vy0 = clamp(params.p2, 0.2, 2.0)
        vz0 = clamp(params.p3, 0.0, 1.0)
        t_end = clamp(params.p4, 5.0, 80.0)
        custom.relativistic = false
        custom.ic_mode = Int32(IC_CARTESIAN)
        custom.x0 = 1.0; custom.y0 = 0.0; custom.z0 = 0.0
        custom.vx0 = 0.0; custom.vy0 = vy0; custom.vz0 = vz0
        custom.t_end = t_end
        custom.steps_per_gyro = Int32(40)
    end
    return nothing
end

function run_custom_simulation!(
        data::TrajectoryData,
        params::SimParams,
        custom::CustomConfig,
        bc::BoundaryConfig,
        E_field::TestParticle.AbstractField,
        B_field::TestParticle.AbstractField;
        e_const::SVector{3, Float64} = SA[0.0, 0.0, 0.0],
        has_const_e::Bool = false,
    )::Nothing
    t0_ns = time_ns()
    data.error_msg = ""

    q_val, m_val = _resolve_custom_qm(custom)
    p = TestParticle.prepare(;
        E = E_field, B = B_field, q = q_val, m = m_val, erased = true,
    )

    r0 = SA[custom.x0, custom.y0, custom.z0]
    b_vec0 = _eval_vec3(p.B, r0, 0.0)
    b0_mag = norm(b_vec0)
    if !isfinite(b0_mag)
        data.error_msg = "B(r0) is non-finite (NaN/Inf) at initial position."
        return nothing
    end
    e_vec0 = _eval_vec3(p.E, r0, 0.0)
    if !all(isfinite, e_vec0)
        data.error_msg = "E(r0) is non-finite (NaN/Inf) at initial position."
        return nothing
    end

    c_val = TestParticle.c
    inv_c2 = inv(c_val^2)
    gamma0 = 1.0
    u_vec = SA[0.0, 0.0, 0.0]

    if custom.ic_mode == Int32(IC_CARTESIAN)
        v0 = SA[custom.vx0, custom.vy0, custom.vz0]
        if custom.relativistic
            v_mag = norm(v0)
            v_cap = 0.999999 * c_val
            v_eff = v_mag >= v_cap ? v0 * (v_cap / v_mag) : v0
            gamma0 = inv(sqrt(max(1.0e-12, 1.0 - (v_eff ⋅ v_eff) * inv_c2)))
            u_vec = gamma0 * v_eff
        else
            u_vec = v0
        end
    else
        ek_ev = max(custom.ek_ev, 1.0e-12)
        alpha = clamp(custom.pitch_deg, 0.0, 180.0) * (Float64(pi) / 180.0)
        phi = custom.azim_deg * (Float64(pi) / 180.0)
        bhat = b0_mag > 1.0e-18 ? b_vec0 / b0_mag : SA[0.0, 0.0, 1.0]
        e1, e2 = TestParticle._unit_perp_vectors(bhat)
        sin_a, cos_a = sincos(alpha)
        sin_p, cos_p = sincos(phi)
        dir = cos_a * bhat + sin_a * (cos_p * e1 + sin_p * e2)
        if custom.relativistic
            gamma0, u_mag = _energy_to_proper_speed(ek_ev, p)
            u_vec = u_mag * dir
        else
            v_mag = sqrt(2.0 * ek_ev * TestParticle.eV / m_val)
            u_vec = v_mag * dir
        end
    end

    u0 = SA[r0[1], r0[2], r0[3], u_vec[1], u_vec[2], u_vec[3]]
    t_end = max(custom.t_end, 1.0e-9)
    t_gyro = b0_mag > 1.0e-18 ?
        2.0 * Float64(pi) * gamma0 / (abs(p.q2m) * b0_mag) : t_end
    spg = max(Float64(custom.steps_per_gyro), 4.0)
    dt_max = b0_mag > 1.0e-18 ? t_gyro / spg : t_end / 400.0
    grid = _plan_time_grid(
        t_end, dt_max;
        min_nt = Int64(200), max_nt = custom.max_nt, max_pts = Int64(1600),
    )

    ts, us, breaks, fate = if custom.relativistic
        Base.invokelatest(
            _solve_custom_rel,
            u0, grid.t_eff, p, params.solver, grid.dt, grid.nt, grid.stride, bc,
        )
    else
        Base.invokelatest(
            _solve_custom_nonrel,
            u0, grid.t_eff, p, params.solver, grid.dt, grid.nt, grid.stride, bc,
        )
    end
    _validate_finite_trajectory!(data, ts, us) || return nothing

    ref_scale = max(norm(r0), bc.kind == Int32(BC_OPEN) ? 0.0 : bc.r_max)
    if bc.kind in (
            Int32(BC_ABSORBING_BOX),
            Int32(BC_REFLECTING_BOX),
            Int32(BC_PERIODIC_BOX),
        )
        ref_scale = max(ref_scale, norm(bc.lo), norm(bc.hi))
    end
    use_re = ref_scale >= 1.0e5
    length_scale = use_re ? inv(TestParticle.Rₑ) : 1.0
    data.length_unit = use_re ? "Re" : "m"
    data.length_scale = length_scale

    u2_0 = u_vec ⋅ u_vec
    ke0_j = custom.relativistic ?
        (m_val * u2_0 / (gamma0 + 1.0)) : (0.5 * m_val * u2_0)
    ke0_ev = ke0_j / TestParticle.eV
    e_unit, e_mult = _choose_energy_unit(ke0_ev)
    b_unit, b_scale = _choose_b_unit(b0_mag)
    data.energy_unit = e_unit
    data.b_unit = b_unit
    data.t_gyro = t_gyro
    data.t_requested = t_end
    data.t_simulated = ts[end]
    data.dt_used = grid.dt
    data.time_capped = grid.capped
    data.exit_fate = fate
    data.boundary_snap = BoundaryConfig(
        bc.kind,
        bc.lo * length_scale,
        bc.hi * length_scale,
        bc.r_min * length_scale,
        bc.r_max * length_scale,
        bc.show_wireframe,
    )

    energy_scale = e_mult / TestParticle.eV
    can_err = (has_const_e || E_field isa TestParticle.ZeroField) &&
        !(bc.kind == Int32(BC_PERIODIC_BOX) && any(!iszero, e_const))
    _populate_common!(
        data, ts, us, breaks, p.B, e_const, p, length_scale, energy_scale, b_scale;
        relativistic = custom.relativistic, compute_energy_err = can_err,
    )

    if params.show_gc && b0_mag > 1.0e-18 && ts[end] > 0.0 &&
            bc.kind == Int32(BC_OPEN)
        try
            gc_dt = min(max(t_gyro, ts[end] / 400.0), max(ts[end] / 150.0, 1.0e-6))
            _trace_gc_rk4!(
                data, u0, p, ts[end], gc_dt, length_scale;
                relativistic = custom.relativistic,
                max_nt = Int64(4000), max_pts = Int64(800),
            )
            _expand_bounds_for_gc!(data)
        catch
            data.has_gc = false
        end
    else
        data.has_gc = false
    end

    _expand_bounds_for_boundary!(data, data.boundary_snap)
    data.solve_ms = Float64(time_ns() - t0_ns) / 1.0e6
    return nothing
end
