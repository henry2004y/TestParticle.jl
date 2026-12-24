@enum ExitFate::Int8 begin
    FATE_ACTIVE = Int8(0)
    FATE_INNER_BOUNDARY = Int8(1)
    FATE_OUTER_BOUNDARY = Int8(2)
    FATE_OUTSIDE = Int8(4)
    FATE_MAX_STEPS = Int8(5)
    FATE_ENERGY_LOW = Int8(6)
    FATE_ENERGY_HIGH = Int8(7)
end

struct SliderSpec
    label::String
    unit::String
    min_val::Float32
    max_val::Float32
    is_int::Bool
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
        Q_PROTON,
        M_PROTON,
        40.0,
        Int32(40),
        Int64(50_000),
    )
end

mutable struct BoundaryConfig
    kind::Int32
    lo::Vec3
    hi::Vec3
    r_min::Float64
    r_max::Float64
    show_wireframe::Bool
end

function BoundaryConfig()
    return BoundaryConfig(
        Int32(BC_OPEN),
        Vec3(-4.0, -4.0, -4.0),
        Vec3(4.0, 4.0, 4.0),
        1.0,
        4.0,
        true,
    )
end

function copy_boundary(bc::BoundaryConfig)::BoundaryConfig
    return BoundaryConfig(bc.kind, bc.lo, bc.hi, bc.r_min, bc.r_max, bc.show_wireframe)
end

mutable struct SolverConfig
    step_mode::Int32
    fixed_dt_mode::Int32
    steps_per_gyro::Int32
    manual_dt::Float64
    dt_min::Float64
    dt_max::Float64
    use_dt_bounds::Bool
    max_steps::Int64
    stop_ek_min::Bool
    ek_min_ev::Float64
    stop_ek_max::Bool
    ek_max_ev::Float64
    user_edited::Bool
end

function SolverConfig()
    return SolverConfig(
        Int32(STEP_FIXED),
        Int32(DT_AUTO_GYRO),
        Int32(40),
        1.0e-3,
        1.0e-10,
        1.0,
        true,
        Int64(50_000),
        false,
        1.0,
        false,
        1.0e8,
        false,
    )
end

function copy_solver_config(sc::SolverConfig)::SolverConfig
    return SolverConfig(
        sc.step_mode,
        sc.fixed_dt_mode,
        sc.steps_per_gyro,
        sc.manual_dt,
        sc.dt_min,
        sc.dt_max,
        sc.use_dt_bounds,
        sc.max_steps,
        sc.stop_ek_min,
        sc.ek_min_ev,
        sc.stop_ek_max,
        sc.ek_max_ev,
        sc.user_edited,
    )
end

struct StopCriteria
    max_steps::Int64
    use_ek_min::Bool
    ek_min_j::Float64
    use_ek_max::Bool
    ek_max_j::Float64
    m_kg::Float64
end

function StopCriteria(max_steps::Int64 = Int64(50_000), m_kg::Float64 = M_PROTON)
    return StopCriteria(max_steps, false, 0.0, false, Inf, m_kg)
end

function _make_stop_criteria(sc::SolverConfig, m_kg::Float64)::StopCriteria
    return StopCriteria(
        max(sc.max_steps, Int64(1)),
        sc.stop_ek_min,
        max(sc.ek_min_ev, 0.0) * EV_SI,
        sc.stop_ek_max,
        max(sc.ek_max_ev, 0.0) * EV_SI,
        m_kg,
    )
end

mutable struct ParticleSpec
    enabled::Bool
    species_idx::Int32
    q_c::Float64
    m_kg::Float64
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
end

function ParticleSpec()
    return ParticleSpec(
        true,
        Int32(1),
        Q_PROTON,
        M_PROTON,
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
    )
end

function copy_particle(p::ParticleSpec)::ParticleSpec
    return ParticleSpec(
        p.enabled,
        p.species_idx,
        p.q_c,
        p.m_kg,
        p.ic_mode,
        p.x0,
        p.y0,
        p.z0,
        p.vx0,
        p.vy0,
        p.vz0,
        p.ek_ev,
        p.pitch_deg,
        p.azim_deg,
    )
end

function particle_from_custom(c::CustomConfig)::ParticleSpec
    return ParticleSpec(
        true,
        c.species_idx,
        c.q_c,
        c.m_kg,
        c.ic_mode,
        c.x0,
        c.y0,
        c.z0,
        c.vx0,
        c.vy0,
        c.vz0,
        c.ek_ev,
        c.pitch_deg,
        c.azim_deg,
    )
end

function sync_custom_from_particle!(c::CustomConfig, p::ParticleSpec)::Nothing
    c.species_idx = p.species_idx
    c.q_c = p.q_c
    c.m_kg = p.m_kg
    c.ic_mode = p.ic_mode
    c.x0 = p.x0
    c.y0 = p.y0
    c.z0 = p.z0
    c.vx0 = p.vx0
    c.vy0 = p.vy0
    c.vz0 = p.vz0
    c.ek_ev = p.ek_ev
    c.pitch_deg = p.pitch_deg
    c.azim_deg = p.azim_deg
    return nothing
end

function _resolve_particle_qm(p::ParticleSpec)::Tuple{Float64, Float64}
    idx = p.species_idx
    idx == Int32(1) && return Q_PROTON, M_PROTON
    idx == Int32(2) && return Q_ELECTRON, M_ELECTRON
    idx == Int32(3) && return Q_POSITRON, M_POSITRON
    return p.q_c, p.m_kg
end

function generate_particle_batch(
        base::ParticleSpec,
        param::Int32,
        count::Int,
        vmin::Float64,
        vmax::Float64;
        log_scale::Bool = false,
    )::Vector{ParticleSpec}
    n = clamp(count, 2, 32)
    out = Vector{ParticleSpec}(undef, n)
    use_log = param == Int32(BATCH_ENERGY) && log_scale && vmin > 0.0 && vmax > 0.0
    for i in 1:n
        frac = Float64(i - 1) / Float64(n - 1)
        val = use_log ? (vmin * (vmax / vmin)^frac) : (vmin + frac * (vmax - vmin))
        p = copy_particle(base)
        p.enabled = true
        if param == Int32(BATCH_PITCH)
            p.ic_mode = Int32(IC_PITCH_ENERGY)
            p.pitch_deg = clamp(val, 0.0, 180.0)
        elseif param == Int32(BATCH_ENERGY)
            p.ic_mode = Int32(IC_PITCH_ENERGY)
            p.ek_ev = max(val, 1.0e-12)
        elseif param == Int32(BATCH_PHASE)
            p.ic_mode = Int32(IC_PITCH_ENERGY)
            p.azim_deg = mod(val, 360.0)
        elseif param == Int32(BATCH_X)
            p.x0 = val
        elseif param == Int32(BATCH_Y)
            p.y0 = val
        else
            p.z0 = val
        end
        out[i] = p
    end
    return out
end

struct ResolvedBoundary
    kind::Int32
    lo::Vec3
    hi::Vec3
    span::Vec3
    r_min::Float64
    r_max::Float64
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
    dt_min_used::Float64
    dt_max_used::Float64
    steps_taken::Int64
    was_adaptive::Bool
    time_capped::Bool
    solve_ms::Float64
    bounds_min::Vec3
    bounds_max::Vec3
    bmag_min::Float64
    bmag_max::Float64
    has_gc::Bool
    has_energy_err::Bool
    exit_fate::ExitFate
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
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, Int64(0), false, false, 0.0,
        Vec3(-1.0, -1.0, -1.0), Vec3(1.0, 1.0, 1.0),
        0.0, 0.0,
        false,
        true,
        FATE_ACTIVE,
        BoundaryConfig(),
        "",
    )
end

@inline function _energy_to_proper_speed(
        ek_ev::Float64, m_kg::Float64,
    )::Tuple{Float64, Float64}
    dgamma = ek_ev * EV_SI / (m_kg * C_SI^2)
    gamma0 = 1.0 + dgamma
    u_mag = C_SI * sqrt(max(0.0, dgamma * (dgamma + 2.0)))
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

struct TimeGridPlan
    nt::Int64
    dt::Float64
    t_eff::Float64
    stride::Int64
    capped::Bool
end

function _plan_time_grid(
        t_req::Float64,
        dt_max::Float64;
        min_nt::Int64 = Int64(200),
        max_nt::Int64 = Int64(50_000),
        max_pts::Int64 = Int64(1600),
    )::TimeGridPlan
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
    return TimeGridPlan(nt, dt, t_eff, stride, capped)
end

function _validate_boundary(
        bc::BoundaryConfig, unit_to_si::Float64,
    )::Tuple{Bool, String, ResolvedBoundary}
    k = bc.kind
    dummy = ResolvedBoundary(
        Int32(BC_OPEN), Vec3(0.0, 0.0, 0.0), Vec3(1.0, 1.0, 1.0), Vec3(1.0, 1.0, 1.0),
        0.0, 1.0,
    )
    k == Int32(BC_OPEN) && return true, "", dummy
    if k == Int32(BC_ABSORBING_BOX) ||
            k == Int32(BC_REFLECTING_BOX) ||
            k == Int32(BC_PERIODIC_BOX)
        lo_si = bc.lo * unit_to_si
        hi_si = bc.hi * unit_to_si
        if !(hi_si.x > lo_si.x && hi_si.y > lo_si.y && hi_si.z > lo_si.z)
            return false, "Box boundary requires hi > lo on all axes.", dummy
        end
        return true, "", ResolvedBoundary(k, lo_si, hi_si, hi_si - lo_si, 0.0, 1.0)
    elseif k == Int32(BC_ABSORBING_SPHERE)
        r_si = bc.r_max * unit_to_si
        r_si > 0.0 || return false, "Sphere radius must be positive.", dummy
        return true, "", ResolvedBoundary(
                k, Vec3(0.0, 0.0, 0.0), Vec3(1.0, 1.0, 1.0), Vec3(1.0, 1.0, 1.0), 0.0, r_si,
            )
    elseif k == Int32(BC_ABSORBING_SHELL)
        r_in = bc.r_min * unit_to_si
        r_out = bc.r_max * unit_to_si
        if !(r_in >= 0.0 && r_out > r_in)
            return false, "Shell requires 0 <= r_min < r_max.", dummy
        end
        return true, "", ResolvedBoundary(
                k, Vec3(0.0, 0.0, 0.0), Vec3(1.0, 1.0, 1.0), Vec3(1.0, 1.0, 1.0),
                r_in, r_out,
            )
    end
    return true, "", dummy
end

@inline function _boundary_fate(r::Vec3, b::ResolvedBoundary)::ExitFate
    k = b.kind
    if k == Int32(BC_ABSORBING_BOX)
        out = r.x < b.lo.x || r.x > b.hi.x ||
            r.y < b.lo.y || r.y > b.hi.y ||
            r.z < b.lo.z || r.z > b.hi.z
        return out ? FATE_OUTER_BOUNDARY : FATE_ACTIVE
    elseif k == Int32(BC_ABSORBING_SPHERE)
        return norm3(r) > b.r_max ? FATE_OUTER_BOUNDARY : FATE_ACTIVE
    elseif k == Int32(BC_ABSORBING_SHELL)
        d = norm3(r)
        d < b.r_min && return FATE_INNER_BOUNDARY
        d > b.r_max && return FATE_OUTER_BOUNDARY
        return FATE_ACTIVE
    end
    return FATE_ACTIVE
end

@inline function _wrap_coord(x::Float64, lo::Float64, hi::Float64, span::Float64)::Float64
    d = x - lo
    k = floor(d / span)
    y = lo + (d - k * span)
    if y >= hi
        y = lo
    elseif y < lo
        y += span
    end
    return y
end

@inline function _reflect_axis(
        x::Float64, vx::Float64, lo::Float64, hi::Float64, span::Float64,
    )::Tuple{Float64, Float64}
    (lo <= x && x <= hi) && return x, vx
    d = x - lo
    k = floor(d / (2.0 * span))
    rem_x = d - k * (2.0 * span)
    rem_x < 0.0 && (rem_x += 2.0 * span)
    if rem_x > span
        return lo + (2.0 * span - rem_x), -vx
    end
    return lo + rem_x, vx
end

@inline function _apply_box_boundary(
        r::Vec3, v::Vec3, b::ResolvedBoundary,
    )::Tuple{Vec3, Vec3, Bool}
    if b.kind == Int32(BC_PERIODIC_BOX)
        rx = _wrap_coord(r.x, b.lo.x, b.hi.x, b.span.x)
        ry = _wrap_coord(r.y, b.lo.y, b.hi.y, b.span.y)
        rz = _wrap_coord(r.z, b.lo.z, b.hi.z, b.span.z)
        rn = Vec3(rx, ry, rz)
        return rn, v, (rx != r.x || ry != r.y || rz != r.z)
    elseif b.kind == Int32(BC_REFLECTING_BOX)
        x1, vx1 = _reflect_axis(r.x, v.x, b.lo.x, b.hi.x, b.span.x)
        x2, vx2 = _reflect_axis(r.y, v.y, b.lo.y, b.hi.y, b.span.y)
        x3, vx3 = _reflect_axis(r.z, v.z, b.lo.z, b.hi.z, b.span.z)
        return Vec3(x1, x2, x3), Vec3(vx1, vx2, vx3), false
    end
    return r, v, false
end

@inline function _boris_rotate(u_minus::Vec3, t_rot::Vec3)::Vec3
    t_mag2 = norm2(t_rot)
    s_rot = (2.0 / (1.0 + t_mag2)) * t_rot
    u_prime = u_minus + cross3(u_minus, t_rot)
    return u_minus + cross3(u_prime, s_rot)
end

@inline function _update_vel_boris(
        u::Vec3, e_val::Vec3, b_val::Vec3, qdt2m::Float64, inv_c2::Float64,
        relativistic::Bool,
    )::Vec3
    qe2m = qdt2m * e_val
    u_minus = u + qe2m
    if relativistic
        gamma_minus = sqrt(1.0 + norm2(u_minus) * inv_c2)
        return _boris_rotate(u_minus, (qdt2m / gamma_minus) * b_val) + qe2m
    end
    return _boris_rotate(u_minus, qdt2m * b_val) + qe2m
end

@inline function _hyper_boris_factors(
        t_mag2::Float64, order_n::Int,
    )::Tuple{Float64, Float64}
    if order_n == 4
        return 1.0 + t_mag2 / 3.0, -1.0 / 3.0
    elseif order_n == 6
        return 1.0 + t_mag2 / 3.0 + 2.0 * t_mag2 * t_mag2 / 15.0,
            -1.0 / 3.0 - 2.0 * t_mag2 / 15.0
    end
    return 1.0, 0.0
end

@inline function _multistep_rotation_coeffs(
        t_n::Vec3, n::Int,
    )::NTuple{4, Float64}
    t_n_mag2 = norm2(t_n)
    if t_n_mag2 < 1.0e-8
        nn = Float64(n)
        c1 = 1.0 - (2.0 * nn * nn) * t_n_mag2
        nt1 = 2.0 * nn
        nt3 = 4.0 * nn * nn * nn
        c6 = (nt1 + nt3) / 3.0
        c2 = nt1 - c6 * t_n_mag2
        c3 = 2.0 * nn * nn - (4.0 * nn * nn + 2.0 * nn * nn * nn * nn) / 3.0 * t_n_mag2
        return c1, c2, c3, c6
    end
    t_n_mag = sqrt(t_n_mag2)
    alpha_n = atan(t_n_mag)
    sin_na, cos_na = sincos(Float64(n) * alpha_n)
    sin_2na = 2.0 * sin_na * cos_na
    cos_2na = cos_na * cos_na - sin_na * sin_na
    c1 = cos_2na
    c2 = sin_2na / t_n_mag
    c3 = 2.0 * sin_na * sin_na / t_n_mag2
    c6 = (Float64(2 * n) - c2) / t_n_mag2
    return c1, c2, c3, c6
end

@inline function _update_vel_multistep(
        v::Vec3, e_val::Vec3, b_val::Vec3, q2m::Float64, dt::Float64,
        n::Int, order_n::Int, relativistic::Bool, inv_c2::Float64,
    )::Vec3
    if !relativistic
        factor = q2m * dt / Float64(2 * n)
        t_n = factor * b_val
        e_n = factor * e_val
        f_n, e_corr = _hyper_boris_factors(norm2(t_n), order_n)
        e_n = f_n * e_n + (e_corr * dot3(e_n, t_n)) * t_n
        t_n = f_n * t_n
        c1, c2, c3, c6 = _multistep_rotation_coeffs(t_n, n)
        t_coeff = muladd(c3, dot3(v, t_n), c6 * dot3(e_n, t_n))
        return c1 * v + c2 * (cross3(v, t_n) + e_n) + c3 * cross3(e_n, t_n) + t_coeff * t_n
    end
    half_qdt2m = 0.5 * q2m * dt
    qe2m = half_qdt2m * e_val
    u_minus = v + qe2m
    gamma_minus = sqrt(1.0 + norm2(u_minus) * inv_c2)
    t_n = (half_qdt2m / (Float64(n) * gamma_minus)) * b_val
    f_n, _ = _hyper_boris_factors(norm2(t_n), order_n)
    t_n = f_n * t_n
    c1, c2, c3, _ = _multistep_rotation_coeffs(t_n, n)
    u_plus = c1 * u_minus + c2 * cross3(u_minus, t_n) + (c3 * dot3(u_minus, t_n)) * t_n
    return u_plus + qe2m
end

@inline function _update_vel(
        v::Vec3, r::Vec3, dt::Float64, t::Float64, q2m::Float64,
        fm::FieldModel, solver::Int32, relativistic::Bool, inv_c2::Float64,
    )::Vec3
    e_val, b_val = eval_eb!(fm, r, t)
    if fm.kind == FIELD_KIND_EXPR && fm.expr.domain_err
        return Vec3(NaN, NaN, NaN)
    end
    if solver == Int32(SOLVER_MB4)
        return _update_vel_multistep(v, e_val, b_val, q2m, dt, 2, 4, relativistic, inv_c2)
    elseif solver == Int32(SOLVER_MB6)
        return _update_vel_multistep(v, e_val, b_val, q2m, dt, 4, 6, relativistic, inv_c2)
    end
    return _update_vel_boris(v, e_val, b_val, 0.5 * q2m * dt, inv_c2, relativistic)
end

@inline function _advance_boris(
        v_half::Vec3, r::Vec3, dt::Float64, t::Float64, q2m::Float64,
        fm::FieldModel, solver::Int32, relativistic::Bool, inv_c2::Float64,
    )::Tuple{Vec3, Vec3}
    v_half_new = _update_vel(v_half, r, dt, t, q2m, fm, solver, relativistic, inv_c2)
    gamma = relativistic ? sqrt(1.0 + norm2(v_half_new) * inv_c2) : 1.0
    r_new = r + v_half_new * (dt / gamma)
    return r_new, v_half_new
end

@inline function _kinetic_energy_j(
        u_vec::Vec3, m_kg::Float64, relativistic::Bool, inv_c2::Float64,
    )::Float64
    u2 = norm2(u_vec)
    if relativistic
        gamma = sqrt(1.0 + u2 * inv_c2)
        return m_kg * u2 / (gamma + 1.0)
    end
    return 0.5 * m_kg * u2
end

@inline function _energy_fate(
        u_vec::Vec3, sc::StopCriteria, relativistic::Bool, inv_c2::Float64,
    )::ExitFate
    (sc.use_ek_min || sc.use_ek_max) || return FATE_ACTIVE
    ke = _kinetic_energy_j(u_vec, sc.m_kg, relativistic, inv_c2)
    sc.use_ek_min && ke < sc.ek_min_j && return FATE_ENERGY_LOW
    sc.use_ek_max && ke > sc.ek_max_j && return FATE_ENERGY_HIGH
    return FATE_ACTIVE
end

function _trace_boris_loop!(
        fm::FieldModel,
        r0::Vec3,
        u0_vel::Vec3,
        q2m::Float64,
        dt::Float64,
        nt::Int64,
        stride::Int64,
        bnd::ResolvedBoundary,
        solver::Int32,
        relativistic::Bool;
        sc::StopCriteria = StopCriteria(),
        hit_max_steps_cap::Bool = false,
        dt_last::Float64 = 0.0,
    )::Tuple{Vector{Float64}, Vector{State6}, Vector{Bool}, ExitFate, Int64}
    inv_c2 = inv(C_SI^2)
    is_box = bnd.kind == Int32(BC_REFLECTING_BOX) || bnd.kind == Int32(BC_PERIODIC_BOX)
    is_abs = bnd.kind == Int32(BC_ABSORBING_BOX) ||
        bnd.kind == Int32(BC_ABSORBING_SPHERE) ||
        bnd.kind == Int32(BC_ABSORBING_SHELL)
    check_energy = sc.use_ek_min || sc.use_ek_max

    r = r0
    u_vel = u0_vel
    if is_box
        r, u_vel, _ = _apply_box_boundary(r, u_vel, bnd)
    elseif is_abs
        f0 = _boundary_fate(r, bnd)
        if f0 != FATE_ACTIVE
            return Float64[0.0], State6[State6(r, u_vel)], Bool[false], f0, Int64(0)
        end
    end

    ef0 = _energy_fate(u_vel, sc, relativistic, inv_c2)
    if ef0 != FATE_ACTIVE
        return Float64[0.0], State6[State6(r, u_vel)], Bool[false], ef0, Int64(0)
    end

    has_last = dt_last > 0.0
    total_steps = has_last ? nt + Int64(1) : nt
    nsave_est = fld(total_steps, stride) + Int64(2)
    ts = Float64[]
    us = State6[]
    breaks = Bool[]
    sizehint!(ts, nsave_est)
    sizehint!(us, nsave_est)
    sizehint!(breaks, nsave_est)

    push!(ts, 0.0)
    push!(us, State6(r, u_vel))
    push!(breaks, false)

    dt_init = (nt == Int64(0) && has_last) ? dt_last : dt
    v_half = _update_vel(
        u_vel, r, -0.5 * dt_init, 0.0, q2m, fm, solver, relativistic, inv_c2,
    )
    if !isfinite3(v_half)
        push!(ts, 0.0)
        push!(us, State6(r, v_half))
        push!(breaks, false)
        return ts, us, breaks, FATE_ACTIVE, Int64(0)
    end

    wrapped_since_save = false
    u_cur = u_vel
    have_u_cur = true
    t_cur = 0.0

    for it in Int64(1):total_steps
        is_tail = has_last && it == total_steps
        dt_step = is_tail ? dt_last : dt
        t_vel = t_cur
        if is_tail && nt > Int64(0)
            if !have_u_cur
                u_cur = _update_vel(
                    v_half, r, 0.5 * dt, t_cur, q2m, fm, solver, relativistic, inv_c2,
                )
                if !isfinite3(u_cur)
                    push!(ts, t_cur)
                    push!(us, State6(r, u_cur))
                    push!(breaks, wrapped_since_save)
                    return ts, us, breaks, FATE_ACTIVE, it - Int64(1)
                end
                have_u_cur = true
            end
            v_half = _update_vel(
                u_cur, r, -0.5 * dt_step, t_cur, q2m, fm, solver, relativistic, inv_c2,
            )
            if !isfinite3(v_half)
                push!(ts, t_cur)
                push!(us, State6(r, v_half))
                push!(breaks, wrapped_since_save)
                return ts, us, breaks, FATE_ACTIVE, it - Int64(1)
            end
        end

        r_new, v_half_new = _advance_boris(
            v_half, r, dt_step, t_vel, q2m, fm, solver, relativistic, inv_c2,
        )
        t_next = is_tail ? (Float64(nt) * dt + dt_last) : (Float64(it) * dt)
        if !(isfinite3(r_new) && isfinite3(v_half_new))
            push!(ts, t_next)
            push!(us, State6(r_new, v_half_new))
            push!(breaks, false)
            return ts, us, breaks, FATE_ACTIVE, it
        end

        if is_abs
            f_out = _boundary_fate(r_new, bnd)
            if f_out != FATE_ACTIVE
                if !have_u_cur
                    u_cur = _update_vel(
                        v_half, r, 0.5 * dt_step, t_cur, q2m, fm, solver,
                        relativistic, inv_c2,
                    )
                end
                if isempty(ts) || ts[end] != t_cur
                    push!(ts, t_cur)
                    push!(us, State6(r, u_cur))
                    push!(breaks, false)
                end
                return ts, us, breaks, f_out, it - Int64(1)
            end
        end

        r_next = r_new
        v_next = v_half_new
        if is_box
            r_next, v_next, wrapped = _apply_box_boundary(r_new, v_half_new, bnd)
            wrapped && (wrapped_since_save = true)
        end

        if fm.kind == FIELD_KIND_GRID && _outside_grid(r_next, fm.grid)
            if !have_u_cur
                u_cur = _update_vel(
                    v_half, r, 0.5 * dt_step, t_cur, q2m, fm, solver,
                    relativistic, inv_c2,
                )
            end
            if isempty(ts) || ts[end] != t_cur
                push!(ts, t_cur)
                push!(us, State6(r, u_cur))
                push!(breaks, wrapped_since_save)
            end
            return ts, us, breaks, FATE_OUTSIDE, it - Int64(1)
        end

        need_save = rem(it, stride) == Int64(0) || it == total_steps
        if is_abs || need_save || check_energy
            u_node = _update_vel(
                v_next, r_next, 0.5 * dt_step, t_next, q2m, fm, solver,
                relativistic, inv_c2,
            )
            if !isfinite3(u_node)
                push!(ts, t_next)
                push!(us, State6(r_next, u_node))
                push!(breaks, wrapped_since_save)
                return ts, us, breaks, FATE_ACTIVE, it
            end
            u_cur = u_node
            have_u_cur = true
            ef = _energy_fate(u_node, sc, relativistic, inv_c2)
            if ef != FATE_ACTIVE
                push!(ts, t_next)
                push!(us, State6(r_next, u_node))
                push!(breaks, wrapped_since_save)
                return ts, us, breaks, ef, it
            end
            if need_save
                push!(ts, t_next)
                push!(us, State6(r_next, u_node))
                push!(breaks, wrapped_since_save)
                wrapped_since_save = false
            end
        else
            have_u_cur = false
        end

        r = r_next
        v_half = v_next
        t_cur = t_next
    end

    final_fate = hit_max_steps_cap ? FATE_MAX_STEPS : FATE_ACTIVE
    return ts, us, breaks, final_fate, total_steps
end

@inline function _propose_adaptive_dt(
        fm::FieldModel,
        r::Vec3,
        u_vec::Vec3,
        t::Float64,
        q2m::Float64,
        spg::Float64,
        dt_min::Float64,
        dt_max::Float64,
        t_rem::Float64,
        relativistic::Bool,
        inv_c2::Float64,
    )::Float64
    _, b_vec = eval_eb!(fm, r, t)
    if fm.kind == FIELD_KIND_EXPR && fm.expr.domain_err
        return NaN
    end
    b_mag = norm3(b_vec)
    isfinite(b_mag) || return NaN
    omega = abs(q2m) * b_mag
    gamma = relativistic ? sqrt(1.0 + norm2(u_vec) * inv_c2) : 1.0
    dt_raw = omega > 1.0e-18 ?
        (2.0 * Float64(pi) * gamma) / (omega * max(spg, 4.0)) : dt_max
    dt_clamped = clamp(dt_raw, dt_min, dt_max)
    return min(dt_clamped, t_rem)
end

function _trace_boris_adaptive_loop!(
        fm::FieldModel,
        r0::Vec3,
        u0_vel::Vec3,
        q2m::Float64,
        t_end::Float64,
        spg::Float64,
        dt_min::Float64,
        dt_max::Float64,
        max_steps::Int64,
        max_pts::Int64,
        bnd::ResolvedBoundary,
        sc::StopCriteria,
        solver::Int32,
        relativistic::Bool,
    )::Tuple{
        Vector{Float64}, Vector{State6}, Vector{Bool}, ExitFate, Int64, Float64, Float64,
    }
    inv_c2 = inv(C_SI^2)
    is_box = bnd.kind == Int32(BC_REFLECTING_BOX) || bnd.kind == Int32(BC_PERIODIC_BOX)
    is_abs = bnd.kind == Int32(BC_ABSORBING_BOX) ||
        bnd.kind == Int32(BC_ABSORBING_SPHERE) ||
        bnd.kind == Int32(BC_ABSORBING_SHELL)
    check_energy = sc.use_ek_min || sc.use_ek_max

    r = r0
    u_vel = u0_vel
    if is_box
        r, u_vel, _ = _apply_box_boundary(r, u_vel, bnd)
    elseif is_abs
        f0 = _boundary_fate(r, bnd)
        if f0 != FATE_ACTIVE
            return Float64[0.0], State6[State6(r, u_vel)], Bool[false], f0,
                Int64(0), 0.0, 0.0
        end
    end

    ef0 = _energy_fate(u_vel, sc, relativistic, inv_c2)
    if ef0 != FATE_ACTIVE
        return Float64[0.0], State6[State6(r, u_vel)], Bool[false], ef0,
            Int64(0), 0.0, 0.0
    end

    ts = Float64[]
    us = State6[]
    breaks = Bool[]
    cap_est = min(max_pts + Int64(4), max_steps + Int64(2))
    sizehint!(ts, cap_est)
    sizehint!(us, cap_est)
    sizehint!(breaks, cap_est)

    push!(ts, 0.0)
    push!(us, State6(r, u_vel))
    push!(breaks, false)

    dt_prev = _propose_adaptive_dt(
        fm, r, u_vel, 0.0, q2m, spg, dt_min, dt_max, t_end, relativistic, inv_c2,
    )
    if !isfinite(dt_prev) || dt_prev <= 0.0
        push!(ts, 0.0)
        push!(us, State6(r, Vec3(NaN, NaN, NaN)))
        push!(breaks, false)
        return ts, us, breaks, FATE_ACTIVE, Int64(0), 0.0, 0.0
    end

    v_half = _update_vel(
        u_vel, r, -0.5 * dt_prev, 0.0, q2m, fm, solver, relativistic, inv_c2,
    )
    if !isfinite3(v_half)
        push!(ts, 0.0)
        push!(us, State6(r, v_half))
        push!(breaks, false)
        return ts, us, breaks, FATE_ACTIVE, Int64(0), dt_prev, dt_prev
    end

    dt_min_used = dt_prev
    dt_max_used = dt_prev
    wrapped_since_save = false
    u_cur = u_vel
    have_u_cur = true
    t_cur = 0.0
    t_tol = 1.0e-12 * max(t_end, 1.0)
    save_interval = t_end / Float64(max(max_pts - Int64(1), Int64(1)))
    next_save_t = save_interval
    steps_taken = Int64(0)

    for it in Int64(1):max_steps
        t_rem = t_end - t_cur
        t_rem <= t_tol && return ts, us, breaks, FATE_ACTIVE, steps_taken,
            dt_min_used, dt_max_used

        if it > Int64(1)
            u_ref = have_u_cur ? u_cur : v_half
            dt_new = _propose_adaptive_dt(
                fm, r, u_ref, t_cur, q2m, spg, dt_min, dt_max, t_rem,
                relativistic, inv_c2,
            )
            if !isfinite(dt_new) || dt_new <= 0.0
                push!(ts, t_cur)
                push!(us, State6(r, Vec3(NaN, NaN, NaN)))
                push!(breaks, wrapped_since_save)
                return ts, us, breaks, FATE_ACTIVE, steps_taken, dt_min_used, dt_max_used
            end
            if abs(dt_new - dt_prev) > 1.0e-6 * dt_prev
                if !have_u_cur
                    u_cur = _update_vel(
                        v_half, r, 0.5 * dt_prev, t_cur, q2m, fm, solver,
                        relativistic, inv_c2,
                    )
                    if !isfinite3(u_cur)
                        push!(ts, t_cur)
                        push!(us, State6(r, u_cur))
                        push!(breaks, wrapped_since_save)
                        return ts, us, breaks, FATE_ACTIVE, steps_taken,
                            dt_min_used, dt_max_used
                    end
                    have_u_cur = true
                end
                v_half = _update_vel(
                    u_cur, r, -0.5 * dt_new, t_cur, q2m, fm, solver,
                    relativistic, inv_c2,
                )
                if !isfinite3(v_half)
                    push!(ts, t_cur)
                    push!(us, State6(r, v_half))
                    push!(breaks, wrapped_since_save)
                    return ts, us, breaks, FATE_ACTIVE, steps_taken,
                        dt_min_used, dt_max_used
                end
                dt_prev = dt_new
            end
        end

        dt_prev < dt_min_used && (dt_min_used = dt_prev)
        dt_prev > dt_max_used && (dt_max_used = dt_prev)

        r_new, v_half_new = _advance_boris(
            v_half, r, dt_prev, t_cur, q2m, fm, solver, relativistic, inv_c2,
        )
        t_next = t_cur + dt_prev
        if !(isfinite3(r_new) && isfinite3(v_half_new))
            push!(ts, t_next)
            push!(us, State6(r_new, v_half_new))
            push!(breaks, false)
            return ts, us, breaks, FATE_ACTIVE, it, dt_min_used, dt_max_used
        end

        if is_abs
            f_out = _boundary_fate(r_new, bnd)
            if f_out != FATE_ACTIVE
                if !have_u_cur
                    u_cur = _update_vel(
                        v_half, r, 0.5 * dt_prev, t_cur, q2m, fm, solver,
                        relativistic, inv_c2,
                    )
                end
                if isempty(ts) || ts[end] != t_cur
                    push!(ts, t_cur)
                    push!(us, State6(r, u_cur))
                    push!(breaks, false)
                end
                return ts, us, breaks, f_out, steps_taken, dt_min_used, dt_max_used
            end
        end

        r_next = r_new
        v_next = v_half_new
        if is_box
            r_next, v_next, wrapped = _apply_box_boundary(r_new, v_half_new, bnd)
            wrapped && (wrapped_since_save = true)
        end

        if fm.kind == FIELD_KIND_GRID && _outside_grid(r_next, fm.grid)
            if !have_u_cur
                u_cur = _update_vel(
                    v_half, r, 0.5 * dt_prev, t_cur, q2m, fm, solver,
                    relativistic, inv_c2,
                )
            end
            if isempty(ts) || ts[end] != t_cur
                push!(ts, t_cur)
                push!(us, State6(r, u_cur))
                push!(breaks, wrapped_since_save)
            end
            return ts, us, breaks, FATE_OUTSIDE, steps_taken, dt_min_used, dt_max_used
        end

        steps_taken = it
        is_last = (t_end - t_next) <= t_tol || it == max_steps
        need_save = t_next >= next_save_t || is_last
        if relativistic || is_abs || need_save || check_energy
            u_node = _update_vel(
                v_next, r_next, 0.5 * dt_prev, t_next, q2m, fm, solver,
                relativistic, inv_c2,
            )
            if !isfinite3(u_node)
                push!(ts, t_next)
                push!(us, State6(r_next, u_node))
                push!(breaks, wrapped_since_save)
                return ts, us, breaks, FATE_ACTIVE, it, dt_min_used, dt_max_used
            end
            u_cur = u_node
            have_u_cur = true
            ef = _energy_fate(u_node, sc, relativistic, inv_c2)
            if ef != FATE_ACTIVE
                push!(ts, t_next)
                push!(us, State6(r_next, u_node))
                push!(breaks, wrapped_since_save)
                return ts, us, breaks, ef, it, dt_min_used, dt_max_used
            end
            if need_save
                push!(ts, t_next)
                push!(us, State6(r_next, u_node))
                push!(breaks, wrapped_since_save)
                wrapped_since_save = false
                while next_save_t <= t_next
                    next_save_t += save_interval
                end
            end
        else
            have_u_cur = false
        end

        r = r_next
        v_half = v_next
        t_cur = t_next

        if is_last
            final_fate = t_cur < t_end * (1.0 - 1.0e-7) ? FATE_MAX_STEPS : FATE_ACTIVE
            return ts, us, breaks, final_fate, it, dt_min_used, dt_max_used
        end
    end

    final_fate = t_cur < t_end * (1.0 - 1.0e-7) ? FATE_MAX_STEPS : FATE_ACTIVE
    return ts, us, breaks, final_fate, steps_taken, dt_min_used, dt_max_used
end

@inline function _outside_grid(r::Vec3, g::GridField3D)::Bool
    g.nx > Int32(1) && (r.x < g.lo.x || r.x > g.hi.x) && return true
    g.ny > Int32(1) && (r.y < g.lo.y || r.y > g.hi.y) && return true
    g.nz > Int32(1) && (r.z < g.lo.z || r.z > g.hi.z) && return true
    return false
end

function _b_and_jacobian(
        fm::FieldModel, r::Vec3, t::Float64,
    )::Tuple{Vec3, Vec3, Vec3, Vec3, Vec3}
    e_val, b_val = eval_eb!(fm, r, t)
    h = max(1.0e-5 * max(norm3(r), 1.0), 1.0e-5)
    inv_2h = 0.5 / h
    _, bx_p = eval_eb!(fm, Vec3(r.x + h, r.y, r.z), t)
    _, bx_m = eval_eb!(fm, Vec3(r.x - h, r.y, r.z), t)
    _, by_p = eval_eb!(fm, Vec3(r.x, r.y + h, r.z), t)
    _, by_m = eval_eb!(fm, Vec3(r.x, r.y - h, r.z), t)
    _, bz_p = eval_eb!(fm, Vec3(r.x, r.y, r.z + h), t)
    _, bz_m = eval_eb!(fm, Vec3(r.x, r.y, r.z - h), t)
    dbdx = (bx_p - bx_m) * inv_2h
    dbdy = (by_p - by_m) * inv_2h
    dbdz = (bz_p - bz_m) * inv_2h
    return e_val, b_val, dbdx, dbdy, dbdz
end

function _full_to_gc(
        r::Vec3, v::Vec3, q::Float64, m::Float64, fm::FieldModel, t::Float64,
        relativistic::Bool,
    )::GCState5
    (q == 0.0 || m <= 0.0) && return GCState5(NaN, NaN, NaN, NaN, NaN)
    q2m = q / m
    e0, b0 = eval_eb!(fm, r, t)
    b0_2 = norm2(b0)
    b0_2 <= 0.0 && return GCState5(NaN, NaN, NaN, NaN, NaN)
    gamma = relativistic ? sqrt(1.0 + norm2(v) / C_SI^2) : 1.0
    v_e0 = cross3(e0, b0) / b0_2
    X = r - cross3(b0, v - gamma * v_e0) / (q2m * b0_2)

    e_x, b_x = eval_eb!(fm, X, t)
    bmag = norm3(b_x)
    bmag <= 0.0 && return GCState5(NaN, NaN, NaN, NaN, NaN)
    inv_b = inv(bmag)
    bhat = b_x * inv_b
    vpar = dot3(bhat, v)
    w = v - vpar * bhat - gamma * (cross3(e_x, bhat) * inv_b)
    mu = 0.5 * m * norm2(w) * inv_b
    return GCState5(X.x, X.y, X.z, vpar, mu)
end

function _trace_gc_rhs(
        y::GCState5, q::Float64, m::Float64, fm::FieldModel, t::Float64,
        relativistic::Bool,
    )::GCState5
    q2m = q / m
    X = Vec3(y.x, y.y, y.z)
    u = y.upar
    mu = y.mu
    e_val, b_val, dbdx, dbdy, dbdz = _b_and_jacobian(fm, X, t)
    if fm.kind == FIELD_KIND_EXPR && fm.expr.domain_err
        return GCState5(NaN, NaN, NaN, NaN, NaN)
    end
    bmag = norm3(b_val)
    bmag <= 0.0 && return GCState5(0.0, 0.0, 0.0, 0.0, 0.0)
    inv_b = inv(bmag)
    bhat = b_val * inv_b
    grad_b = Vec3(dot3(dbdx, bhat), dot3(dbdy, bhat), dot3(dbdz, bhat))
    curl_b = Vec3(dbdy.z - dbdz.y, dbdz.x - dbdx.z, dbdx.y - dbdy.x)
    curl_bhat = (curl_b + cross3(bhat, grad_b)) * inv_b

    inv_gamma = if relativistic
        u2 = u * u + 2.0 * mu * bmag / m
        inv(sqrt(1.0 + max(u2, 0.0) / C_SI^2))
    else
        1.0
    end

    b_eff = b_val + (u / q2m) * curl_bhat
    e_eff = e_val - (mu * inv_gamma / q) * grad_b
    bpar_eff = dot3(bhat, b_eff)
    abs(bpar_eff) <= 1.0e-30 && return GCState5(NaN, NaN, NaN, NaN, NaN)
    inv_bpar_eff = inv(bpar_eff)

    dx = ((u * inv_gamma) * b_eff + cross3(e_eff, bhat)) * inv_bpar_eff
    du = q2m * inv_bpar_eff * dot3(b_eff, e_eff)
    return GCState5(dx.x, dx.y, dx.z, du, 0.0)
end

function _trace_gc_rk4!(
        data::TrajectoryData,
        r0::Vec3,
        u0_vel::Vec3,
        q::Float64,
        m::Float64,
        fm::FieldModel,
        t_end::Float64,
        dt_target::Float64,
        length_scale::Float64;
        relativistic::Bool = false,
        min_nt::Int64 = Int64(150),
        max_nt::Int64 = Int64(20_000),
        max_pts::Int64 = Int64(800),
    )::Nothing
    y = _full_to_gc(r0, u0_vel, q, m, fm, 0.0, relativistic)
    if !isfinite_gc(y)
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
    push!(data.gc_xs, y.x * length_scale)
    push!(data.gc_ys, y.y * length_scale)
    push!(data.gc_zs, y.z * length_scale)

    for it in Int64(1):nt
        t = Float64(it - Int64(1)) * dt
        k1 = _trace_gc_rhs(y, q, m, fm, t, relativistic)
        k2 = _trace_gc_rhs(y + (0.5 * dt) * k1, q, m, fm, t + 0.5 * dt, relativistic)
        k3 = _trace_gc_rhs(y + (0.5 * dt) * k2, q, m, fm, t + 0.5 * dt, relativistic)
        k4 = _trace_gc_rhs(y + dt * k3, q, m, fm, t + dt, relativistic)
        y = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        isfinite_gc(y) || break
        if rem(it, stride) == Int64(0) || it == nt
            push!(data.gc_ts, Float64(it) * dt)
            push!(data.gc_xs, y.x * length_scale)
            push!(data.gc_ys, y.y * length_scale)
            push!(data.gc_zs, y.z * length_scale)
        end
    end
    data.has_gc = length(data.gc_ts) >= 2
    return nothing
end

function _validate_finite_trajectory!(
        data::TrajectoryData, ts::Vector{Float64}, us::Vector{State6},
    )::Bool
    if isempty(ts) || isempty(us)
        data.error_msg = "Simulation produced no trajectory samples."
        return false
    end
    @inbounds for i in eachindex(ts, us)
        ui = us[i]
        if !(isfinite(ts[i]) && isfinite3(ui.r) && isfinite3(ui.u))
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
        us::Vector{State6},
        breaks::Vector{Bool},
        fm::FieldModel,
        efield_const::Vec3,
        q::Float64,
        m::Float64,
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
    b_min = Inf; b_max = -Inf
    e0_tot = 0.0
    e_max_err = 0.0
    inv_c2 = inv(C_SI^2)

    @inbounds for i in 1:n
        ui = us[i]
        r = ui.r
        u_vec = ui.u
        xs_d = r.x * length_scale
        ys_d = r.y * length_scale
        zs_d = r.z * length_scale

        if relativistic
            u2 = norm2(u_vec)
            gamma = sqrt(1.0 + u2 * inv_c2)
            v = u_vec / gamma
            ke_j = m * u2 / (gamma + 1.0)
        else
            v = u_vec
            ke_j = 0.5 * m * norm2(v)
        end

        data.ts[i] = ts[i]
        data.xs[i] = xs_d
        data.ys[i] = ys_d
        data.zs[i] = zs_d
        data.vxs[i] = v.x
        data.vys[i] = v.y
        data.vzs[i] = v.z
        data.periodic_breaks[i] = i <= length(breaks) ? breaks[i] : false

        data.energy[i] = ke_j * energy_scale
        _, b_vec = eval_eb!(fm, r, ts[i])
        b_n = norm3(b_vec)
        bv = isfinite(b_n) ? b_n * b_scale : 0.0
        data.bmag[i] = bv
        bv < b_min && (b_min = bv)
        bv > b_max && (b_max = bv)

        if compute_energy_err
            e_tot = ke_j - q * dot3(efield_const, r)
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
    data.bounds_min = Vec3(min_x, min_y, min_z)
    data.bounds_max = Vec3(max_x, max_y, max_z)
    data.bmag_min = isfinite(b_min) ? b_min : 0.0
    data.bmag_max = isfinite(b_max) ? b_max : 0.0
    return nothing
end

function _expand_bounds_for_gc!(data::TrajectoryData)::Nothing
    !data.has_gc && return nothing
    min_x = data.bounds_min.x; min_y = data.bounds_min.y; min_z = data.bounds_min.z
    max_x = data.bounds_max.x; max_y = data.bounds_max.y; max_z = data.bounds_max.z
    @inbounds for i in eachindex(data.gc_xs)
        gx, gy, gz = data.gc_xs[i], data.gc_ys[i], data.gc_zs[i]
        gx < min_x && (min_x = gx)
        gy < min_y && (min_y = gy)
        gz < min_z && (min_z = gz)
        gx > max_x && (max_x = gx)
        gy > max_y && (max_y = gy)
        gz > max_z && (max_z = gz)
    end
    data.bounds_min = Vec3(min_x, min_y, min_z)
    data.bounds_max = Vec3(max_x, max_y, max_z)
    return nothing
end

function _expand_bounds_for_boundary!(
        data::TrajectoryData, bc::BoundaryConfig,
    )::Nothing
    (bc.kind == Int32(BC_OPEN) || !bc.show_wireframe) && return nothing
    min_x = data.bounds_min.x; min_y = data.bounds_min.y; min_z = data.bounds_min.z
    max_x = data.bounds_max.x; max_y = data.bounds_max.y; max_z = data.bounds_max.z
    if bc.kind == Int32(BC_ABSORBING_BOX) ||
            bc.kind == Int32(BC_REFLECTING_BOX) ||
            bc.kind == Int32(BC_PERIODIC_BOX)
        min_x = min(min_x, bc.lo.x)
        min_y = min(min_y, bc.lo.y)
        min_z = min(min_z, bc.lo.z)
        max_x = max(max_x, bc.hi.x)
        max_y = max(max_y, bc.hi.y)
        max_z = max(max_z, bc.hi.z)
    else
        rm = bc.r_max
        min_x = min(min_x, -rm)
        min_y = min(min_y, -rm)
        min_z = min(min_z, -rm)
        max_x = max(max_x, rm)
        max_y = max(max_y, rm)
        max_z = max(max_z, rm)
    end
    data.bounds_min = Vec3(min_x, min_y, min_z)
    data.bounds_max = Vec3(max_x, max_y, max_z)
    return nothing
end

function _validate_solver_config(sc::SolverConfig)::Tuple{Bool, String}
    if sc.max_steps < Int64(1)
        return false, "Max steps must be at least 1."
    end
    if sc.step_mode == Int32(STEP_FIXED) && sc.fixed_dt_mode == Int32(DT_MANUAL)
        if !(isfinite(sc.manual_dt) && sc.manual_dt > 0.0)
            return false, "Manual dt must be positive and finite."
        end
    elseif sc.step_mode == Int32(STEP_ADAPTIVE) && sc.use_dt_bounds
        if !(isfinite(sc.dt_min) && sc.dt_min > 0.0)
            return false, "dt min must be positive and finite."
        end
        if !(isfinite(sc.dt_max) && sc.dt_max >= sc.dt_min)
            return false, "dt max must be >= dt min."
        end
    end
    if sc.stop_ek_min && sc.stop_ek_max && sc.ek_min_ev >= sc.ek_max_ev
        return false, "Energy stopping criteria require Ek min < Ek max."
    end
    return true, ""
end

function _run_boris_with_config!(
        fm::FieldModel,
        r0::Vec3,
        u_vec::Vec3,
        q2m::Float64,
        m_val::Float64,
        t_end::Float64,
        dt_auto::Float64,
        spg_default::Float64,
        bnd::ResolvedBoundary,
        solver::Int32,
        relativistic::Bool,
        sc_cfg::SolverConfig;
        min_nt::Int64 = Int64(200),
        max_pts::Int64 = Int64(1600),
    )
    stop_crit = _make_stop_criteria(sc_cfg, m_val)
    max_steps = max(sc_cfg.max_steps, Int64(1))
    if sc_cfg.step_mode == Int32(STEP_ADAPTIVE)
        spg = max(Float64(sc_cfg.steps_per_gyro), 4.0)
        dt_min = sc_cfg.use_dt_bounds ? max(sc_cfg.dt_min, 1.0e-15) : 1.0e-15
        dt_max = sc_cfg.use_dt_bounds ?
            max(sc_cfg.dt_max, dt_min) : max(t_end / 10.0, dt_min)
        ts, us, breaks, fate, steps_taken, dt_min_u, dt_max_u =
            _trace_boris_adaptive_loop!(
            fm, r0, u_vec, q2m, t_end, spg, dt_min, dt_max, max_steps,
            max_pts, bnd, stop_crit, solver, relativistic,
        )
        t_sim = isempty(ts) ? 0.0 : ts[end]
        dt_avg = steps_taken > Int64(0) ? t_sim / Float64(steps_taken) : dt_min_u
        return (
            ts = ts,
            us = us,
            breaks = breaks,
            fate = fate,
            steps_taken = steps_taken,
            dt_used = dt_avg,
            dt_min_used = dt_min_u,
            dt_max_used = dt_max_u,
            was_adaptive = true,
            capped = (fate == FATE_MAX_STEPS),
        )
    end

    if sc_cfg.fixed_dt_mode == Int32(DT_MANUAL)
        dt_target = max(sc_cfg.manual_dt, 1.0e-30)
        rem_tol = 1.0e-12 * max(t_end, dt_target)
        ratio = abs(t_end) / dt_target
        dt_last = 0.0
        if !isfinite(ratio) || ratio > Float64(max_steps) + 1.0
            nt = max_steps
            dt = dt_target
            capped = true
        else
            n_full = floor(Int64, ratio)
            rem_t = t_end - Float64(n_full) * dt_target
            if rem_t >= dt_target - rem_tol
                n_full += Int64(1)
                rem_t = 0.0
            end
            if n_full == Int64(0)
                nt = Int64(1)
                dt = t_end
                capped = false
            elseif rem_t <= rem_tol
                if n_full > max_steps
                    nt = max_steps
                    dt = dt_target
                    capped = true
                else
                    nt = n_full
                    dt = dt_target
                    capped = false
                end
            else
                if n_full >= max_steps
                    nt = max_steps
                    dt = dt_target
                    capped = true
                else
                    nt = n_full
                    dt = dt_target
                    dt_last = rem_t
                    capped = false
                end
            end
        end
        total_steps = nt + (dt_last > 0.0 ? Int64(1) : Int64(0))
        stride = max(Int64(1), cld(total_steps, max_pts - Int64(1)))
        ts, us, breaks, fate, steps_taken = _trace_boris_loop!(
            fm, r0, u_vec, q2m, dt, nt, stride, bnd, solver, relativistic;
            sc = stop_crit,
            hit_max_steps_cap = capped,
            dt_last = dt_last,
        )
        return (
            ts = ts,
            us = us,
            breaks = breaks,
            fate = fate,
            steps_taken = steps_taken,
            dt_used = dt,
            dt_min_used = dt_last > 0.0 ? min(dt, dt_last) : dt,
            dt_max_used = dt,
            was_adaptive = false,
            capped = capped || fate == FATE_MAX_STEPS,
        )
    else
        spg_eff = max(Float64(sc_cfg.steps_per_gyro), 4.0)
        dt_target = spg_default > 0.0 ? dt_auto * (spg_default / spg_eff) : dt_auto
        grid = _plan_time_grid(
            t_end, dt_target;
            min_nt = min(min_nt, max_steps), max_nt = max_steps, max_pts = max_pts,
        )
    end

    ts, us, breaks, fate, steps_taken = _trace_boris_loop!(
        fm, r0, u_vec, q2m, grid.dt, grid.nt, grid.stride, bnd, solver,
        relativistic;
        sc = stop_crit,
        hit_max_steps_cap = grid.capped,
    )
    return (
        ts = ts,
        us = us,
        breaks = breaks,
        fate = fate,
        steps_taken = steps_taken,
        dt_used = grid.dt,
        dt_min_used = grid.dt,
        dt_max_used = grid.dt,
        was_adaptive = false,
        capped = grid.capped || fate == FATE_MAX_STEPS,
    )
end

function run_simulation!(
        data::TrajectoryData,
        params::SimParams,
        bc::BoundaryConfig = BoundaryConfig();
        solver_cfg::Union{Nothing, SolverConfig} = nothing,
    )::Nothing
    t0_ns = time_ns()
    data.error_msg = ""
    if solver_cfg !== nothing
        ok_sc, err_sc = _validate_solver_config(solver_cfg)
        if !ok_sc
            data.error_msg = err_sc
            return nothing
        end
    end

    scen = params.scenario
    q_val = params.species == Int32(2) ? Q_ELECTRON : Q_PROTON
    m_val = params.species == Int32(2) ? M_ELECTRON : M_PROTON
    q2m = q_val / m_val
    fm = preset_field_bundle(scen, params)

    unit_to_si = (scen == Int32(SCENARIO_DIPOLE) || scen == Int32(SCENARIO_XLINE)) ?
        R_EARTH : 1.0
    ok_bc, err_bc, bnd = _validate_boundary(bc, unit_to_si)
    if !ok_bc
        data.error_msg = err_bc
        return nothing
    end

    if scen == Int32(SCENARIO_DIPOLE)
        ek_mev = clamp(params.p1, 5.0, 100.0)
        pitch_deg = clamp(params.p2, 15.0, 85.0)
        l_shell = clamp(params.p3, 1.8, 4.0)
        t_end = clamp(params.p4, 0.5, 20.0)

        gamma0, u_mag = _energy_to_proper_speed(ek_mev * 1.0e6, m_val)
        alpha = pitch_deg * (Float64(pi) / 180.0)
        r0 = sph2cart3(l_shell * R_EARTH, Float64(pi) / 2.0, 0.0)
        u_vec = sph2cart3(u_mag, alpha, 0.0)

        _, b0 = eval_eb!(fm, r0, 0.0)
        b_eq = norm3(b0)
        t_gyro = 2.0 * Float64(pi) * gamma0 / (abs(q2m) * b_eq)
        t_gyro_min = t_gyro * sin(alpha)^2
        dt_max = t_gyro_min / 25.0

        if solver_cfg === nothing
            grid = _plan_time_grid(
                t_end, dt_max;
                min_nt = Int64(200), max_nt = Int64(50_000), max_pts = Int64(1600),
            )
            ts, us, breaks, fate, steps_taken = _trace_boris_loop!(
                fm, r0, u_vec, q2m, grid.dt, grid.nt, grid.stride, bnd,
                params.solver, true;
                hit_max_steps_cap = grid.capped,
            )
            dt_used = grid.dt
            dt_min_used = grid.dt
            dt_max_used = grid.dt
            was_adaptive = false
            capped = grid.capped
        else
            res = _run_boris_with_config!(
                fm, r0, u_vec, q2m, m_val, t_end, dt_max, 25.0, bnd,
                params.solver, true, solver_cfg;
                min_nt = Int64(200), max_pts = Int64(1600),
            )
            ts, us, breaks, fate = res.ts, res.us, res.breaks, res.fate
            steps_taken = res.steps_taken
            dt_used = res.dt_used
            dt_min_used = res.dt_min_used
            dt_max_used = res.dt_max_used
            was_adaptive = res.was_adaptive
            capped = res.capped
        end
        _validate_finite_trajectory!(data, ts, us) || return nothing

        inv_re = inv(R_EARTH)
        data.length_unit = "Re"
        data.length_scale = inv_re
        data.energy_unit = "MeV"
        data.b_unit = "uT"
        data.t_gyro = t_gyro
        data.t_requested = t_end
        data.t_simulated = ts[end]
        data.dt_used = dt_used
        data.dt_min_used = dt_min_used
        data.dt_max_used = dt_max_used
        data.steps_taken = steps_taken
        data.was_adaptive = was_adaptive
        data.time_capped = capped
        data.exit_fate = fate
        data.boundary_snap = copy_boundary(bc)

        energy_scale = inv(1.0e6 * EV_SI)
        _populate_common!(
            data, ts, us, breaks, fm, Vec3(0.0, 0.0, 0.0), q_val, m_val,
            inv_re, energy_scale, 1.0e6;
            relativistic = true,
        )

        if params.show_gc && bc.kind == Int32(BC_OPEN) && ts[end] > 0.0
            gc_dt = min(0.005, max(ts[end] / 300.0, 1.0e-5))
            _trace_gc_rk4!(
                data, r0, u_vec, q_val, m_val, fm, ts[end], gc_dt, inv_re;
                relativistic = true,
            )
        else
            data.has_gc = false
        end

        lim = max(2.2, l_shell + 0.35)
        lim_z = max(1.0, 0.65 * l_shell)
        data.bounds_min = Vec3(
            min(data.bounds_min.x, -lim),
            min(data.bounds_min.y, -lim),
            min(data.bounds_min.z, -lim_z),
        )
        data.bounds_max = Vec3(
            max(data.bounds_max.x, lim),
            max(data.bounds_max.y, lim),
            max(data.bounds_max.z, lim_z),
        )
    elseif scen == Int32(SCENARIO_EXB)
        vy0 = clamp(params.p3, 0.0, 2.0)
        t_end = clamp(params.p4, 5.0, 80.0)
        e0 = fm.e_const
        b0 = fm.b_const

        r0 = Vec3(1.0, 0.0, 0.0)
        v0 = Vec3(0.0, vy0, 0.15)
        b_mag = norm3(b0)
        t_gyro = 2.0 * Float64(pi) / (abs(q2m) * b_mag)
        dt_max = min(0.05, t_gyro / 40.0)

        if solver_cfg === nothing
            grid = _plan_time_grid(
                t_end, dt_max;
                min_nt = Int64(200), max_nt = Int64(50_000), max_pts = Int64(1000),
            )
            ts, us, breaks, fate, steps_taken = _trace_boris_loop!(
                fm, r0, v0, q2m, grid.dt, grid.nt, grid.stride, bnd,
                params.solver, false;
                hit_max_steps_cap = grid.capped,
            )
            dt_used = grid.dt
            dt_min_used = grid.dt
            dt_max_used = grid.dt
            was_adaptive = false
            capped = grid.capped
        else
            res = _run_boris_with_config!(
                fm, r0, v0, q2m, m_val, t_end, dt_max, 40.0, bnd,
                params.solver, false, solver_cfg;
                min_nt = Int64(200), max_pts = Int64(1000),
            )
            ts, us, breaks, fate = res.ts, res.us, res.breaks, res.fate
            steps_taken = res.steps_taken
            dt_used = res.dt_used
            dt_min_used = res.dt_min_used
            dt_max_used = res.dt_max_used
            was_adaptive = res.was_adaptive
            capped = res.capped
        end
        _validate_finite_trajectory!(data, ts, us) || return nothing

        data.length_unit = "m"
        data.length_scale = 1.0
        data.energy_unit = "neV"
        data.b_unit = "nT"
        data.t_gyro = t_gyro
        data.t_requested = t_end
        data.t_simulated = ts[end]
        data.dt_used = dt_used
        data.dt_min_used = dt_min_used
        data.dt_max_used = dt_max_used
        data.steps_taken = steps_taken
        data.was_adaptive = was_adaptive
        data.time_capped = capped
        data.exit_fate = fate
        data.boundary_snap = copy_boundary(bc)

        energy_scale = 1.0e9 / EV_SI
        can_err = !(bc.kind == Int32(BC_PERIODIC_BOX) && !iszero3(e0))
        _populate_common!(
            data, ts, us, breaks, fm, e0, q_val, m_val, 1.0, energy_scale, 1.0e9;
            compute_energy_err = can_err,
        )

        if params.show_gc && bc.kind == Int32(BC_OPEN)
            b2 = norm2(b0)
            v_e = cross3(e0, b0) / b2
            xgc0 = r0 - cross3(b0, v0 - v_e) / (q2m * b2)
            bhat = b0 / b_mag
            v_gc = v_e + dot3(v0, bhat) * bhat
            n = length(data.ts)
            resize!(data.gc_ts, n)
            resize!(data.gc_xs, n)
            resize!(data.gc_ys, n)
            resize!(data.gc_zs, n)
            @inbounds for i in 1:n
                t = data.ts[i]
                data.gc_ts[i] = t
                data.gc_xs[i] = xgc0.x + v_gc.x * t
                data.gc_ys[i] = xgc0.y + v_gc.y * t
                data.gc_zs[i] = xgc0.z + v_gc.z * t
            end
            data.has_gc = true
            _expand_bounds_for_gc!(data)
        else
            data.has_gc = false
        end
    elseif scen == Int32(SCENARIO_XLINE)
        ek0_kev = clamp(params.p1, 0.2, 10.0)
        bn_nt = clamp(params.p3, 0.2, 4.0)
        t_end = clamp(params.p4, 5.0, 120.0)
        e0 = fm.e_const

        gamma0, u_mag = _energy_to_proper_speed(ek0_kev * 1.0e3, m_val)
        r0 = Vec3(-R_EARTH, 0.0, 0.1 * R_EARTH)
        u_vec = Vec3(u_mag, 0.0, 0.0)

        _, b0_vec = eval_eb!(fm, r0, 0.0)
        b_local = max(norm3(b0_vec), 1.0e-12)
        t_gyro = 2.0 * Float64(pi) * gamma0 / (abs(q2m) * b_local)
        b_ref = max(b_local, hypot(20.0e-9, bn_nt * 1.0e-9))
        dt_max = 2.0 * Float64(pi) * gamma0 / (abs(q2m) * b_ref) / 25.0

        if solver_cfg === nothing
            grid = _plan_time_grid(
                t_end, dt_max;
                min_nt = Int64(250), max_nt = Int64(50_000), max_pts = Int64(1200),
            )
            ts, us, breaks, fate, steps_taken = _trace_boris_loop!(
                fm, r0, u_vec, q2m, grid.dt, grid.nt, grid.stride, bnd,
                params.solver, true;
                hit_max_steps_cap = grid.capped,
            )
            dt_used = grid.dt
            dt_min_used = grid.dt
            dt_max_used = grid.dt
            was_adaptive = false
            capped = grid.capped
        else
            res = _run_boris_with_config!(
                fm, r0, u_vec, q2m, m_val, t_end, dt_max, 25.0, bnd,
                params.solver, true, solver_cfg;
                min_nt = Int64(250), max_pts = Int64(1200),
            )
            ts, us, breaks, fate = res.ts, res.us, res.breaks, res.fate
            steps_taken = res.steps_taken
            dt_used = res.dt_used
            dt_min_used = res.dt_min_used
            dt_max_used = res.dt_max_used
            was_adaptive = res.was_adaptive
            capped = res.capped
        end
        _validate_finite_trajectory!(data, ts, us) || return nothing

        inv_re = inv(R_EARTH)
        data.length_unit = "Re"
        data.length_scale = inv_re
        data.energy_unit = "keV"
        data.b_unit = "nT"
        data.t_gyro = t_gyro
        data.t_requested = t_end
        data.t_simulated = ts[end]
        data.dt_used = dt_used
        data.dt_min_used = dt_min_used
        data.dt_max_used = dt_max_used
        data.steps_taken = steps_taken
        data.was_adaptive = was_adaptive
        data.time_capped = capped
        data.exit_fate = fate
        data.boundary_snap = copy_boundary(bc)

        energy_scale = inv(1.0e3 * EV_SI)
        can_err = !(bc.kind == Int32(BC_PERIODIC_BOX) && !iszero3(e0))
        _populate_common!(
            data, ts, us, breaks, fm, e0, q_val, m_val, inv_re, energy_scale, 1.0e9;
            relativistic = true, compute_energy_err = can_err,
        )
        data.has_gc = false
    else
        vy0 = clamp(params.p2, 0.2, 2.0)
        vz0 = clamp(params.p3, 0.0, 1.0)
        t_end = clamp(params.p4, 5.0, 80.0)

        r0 = Vec3(1.0, 0.0, 0.0)
        v0 = Vec3(0.0, vy0, vz0)
        _, b0_vec = eval_eb!(fm, r0, 0.0)
        b_mag = norm3(b0_vec)
        t_gyro = 2.0 * Float64(pi) / (abs(q2m) * b_mag)
        dt_max = min(0.05, t_gyro / 40.0)

        if solver_cfg === nothing
            grid = _plan_time_grid(
                t_end, dt_max;
                min_nt = Int64(200), max_nt = Int64(50_000), max_pts = Int64(1000),
            )
            ts, us, breaks, fate, steps_taken = _trace_boris_loop!(
                fm, r0, v0, q2m, grid.dt, grid.nt, grid.stride, bnd,
                params.solver, false;
                hit_max_steps_cap = grid.capped,
            )
            dt_used = grid.dt
            dt_min_used = grid.dt
            dt_max_used = grid.dt
            was_adaptive = false
            capped = grid.capped
        else
            res = _run_boris_with_config!(
                fm, r0, v0, q2m, m_val, t_end, dt_max, 40.0, bnd,
                params.solver, false, solver_cfg;
                min_nt = Int64(200), max_pts = Int64(1000),
            )
            ts, us, breaks, fate = res.ts, res.us, res.breaks, res.fate
            steps_taken = res.steps_taken
            dt_used = res.dt_used
            dt_min_used = res.dt_min_used
            dt_max_used = res.dt_max_used
            was_adaptive = res.was_adaptive
            capped = res.capped
        end
        _validate_finite_trajectory!(data, ts, us) || return nothing

        data.length_unit = "m"
        data.length_scale = 1.0
        data.energy_unit = "neV"
        data.b_unit = "nT"
        data.t_gyro = t_gyro
        data.t_requested = t_end
        data.t_simulated = ts[end]
        data.dt_used = dt_used
        data.dt_min_used = dt_min_used
        data.dt_max_used = dt_max_used
        data.steps_taken = steps_taken
        data.was_adaptive = was_adaptive
        data.time_capped = capped
        data.exit_fate = fate
        data.boundary_snap = copy_boundary(bc)

        energy_scale = 1.0e9 / EV_SI
        _populate_common!(
            data, ts, us, breaks, fm, Vec3(0.0, 0.0, 0.0), q_val, m_val,
            1.0, energy_scale, 1.0e9,
        )

        if params.show_gc && bc.kind == Int32(BC_OPEN) && ts[end] > 0.0
            gc_dt = min(0.05, max(ts[end] / 200.0, 1.0e-5))
            _trace_gc_rk4!(
                data, r0, v0, q_val, m_val, fm, ts[end], gc_dt, 1.0;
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

function _preset_unit_to_si(scenario::Int32)::Float64
    return (scenario == Int32(SCENARIO_DIPOLE) || scenario == Int32(SCENARIO_XLINE)) ?
        R_EARTH : 1.0
end

function _rescale_boundary!(bc::BoundaryConfig, scale::Float64)::Nothing
    (scale == 1.0 || bc.kind == Int32(BC_OPEN)) && return nothing
    bc.lo = bc.lo * scale
    bc.hi = bc.hi * scale
    bc.r_min = bc.r_min * scale
    bc.r_max = bc.r_max * scale
    return nothing
end

function _resolve_custom_qm(custom::CustomConfig)::Tuple{Float64, Float64}
    idx = custom.species_idx
    idx == Int32(1) && return Q_PROTON, M_PROTON
    idx == Int32(2) && return Q_ELECTRON, M_ELECTRON
    idx == Int32(3) && return Q_POSITRON, M_POSITRON
    return custom.q_c, custom.m_kg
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

function _fmt_compact_val(v::Float64)::String
    v == 0.0 && return "0"
    !isfinite(v) && return string(v)
    av = abs(v)
    if av >= 1.0e-2 && av < 1.0e4
        return string(round(v; sigdigits = 4))
    end
    exp10 = floor(Int, log10(av))
    mant = round(v / (10.0^exp10); digits = 2)
    if abs(mant) >= 10.0
        mant /= 10.0
        exp10 += 1
    end
    return string(mant) * "e" * string(exp10)
end

function format_grid_inspector_lines(fm::FieldModel)::Vector{String}
    fm.has_grid_bounds || return String[]
    g = fm.grid
    kind_str = g.is_uniform ? "Uniform" : "Rectilinear"
    b_unit, b_scale = _choose_b_unit(max(g.b_max, g.b_min))
    lines = String[
        "Grid: " * kind_str * " ($(g.nx)x$(g.ny)x$(g.nz))",
        "X: [" * _fmt_compact_val(g.lo.x) * ", " * _fmt_compact_val(g.hi.x) * "] m",
        "Y: [" * _fmt_compact_val(g.lo.y) * ", " * _fmt_compact_val(g.hi.y) * "] m",
        "Z: [" * _fmt_compact_val(g.lo.z) * ", " * _fmt_compact_val(g.hi.z) * "] m",
        g.has_e ? "Fields: B + E (SI)" : "Fields: B only (E = 0, SI)",
        "|B|: " * _fmt_compact_val(g.b_min * b_scale) * " .. " *
            _fmt_compact_val(g.b_max * b_scale) * " " * b_unit,
    ]
    if g.has_e
        push!(
            lines,
            "|E|: " * _fmt_compact_val(g.e_min) * " .. " *
                _fmt_compact_val(g.e_max) * " V/m",
        )
    end
    return lines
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
    custom.q_c = Q_PROTON
    custom.m_kg = M_PROTON
    custom.t_end = 40.0
    custom.steps_per_gyro = Int32(40)
    custom.max_nt = Int64(50_000)
    return nothing
end

function sync_custom_from_preset!(custom::CustomConfig, params::SimParams)::Nothing
    scen = params.scenario
    custom.species_idx = params.species == Int32(2) ? Int32(2) : Int32(1)
    q_val = custom.species_idx == Int32(2) ? Q_ELECTRON : Q_PROTON
    m_val = custom.species_idx == Int32(2) ? M_ELECTRON : M_PROTON
    custom.q_c = q_val
    custom.m_kg = m_val

    if scen == Int32(SCENARIO_DIPOLE)
        ek_mev = clamp(params.p1, 5.0, 100.0)
        pitch_deg = clamp(params.p2, 15.0, 85.0)
        l_shell = clamp(params.p3, 1.8, 4.0)
        t_end = clamp(params.p4, 0.5, 20.0)
        r0 = sph2cart3(l_shell * R_EARTH, Float64(pi) / 2.0, 0.0)
        custom.relativistic = true
        custom.ic_mode = Int32(IC_PITCH_ENERGY)
        custom.x0 = r0.x; custom.y0 = r0.y; custom.z0 = r0.z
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
        ek_j = ek0_kev * 1.0e3 * EV_SI
        dgamma = ek_j / (m_val * C_SI^2)
        gamma0 = 1.0 + dgamma
        v_mag = C_SI * sqrt(max(0.0, dgamma * (dgamma + 2.0))) / gamma0
        custom.relativistic = true
        custom.ic_mode = Int32(IC_CARTESIAN)
        custom.x0 = -R_EARTH; custom.y0 = 0.0; custom.z0 = 0.1 * R_EARTH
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

function _prepare_particle_ic(
        p::ParticleSpec,
        relativistic::Bool,
        fm::FieldModel,
    )
    q_val, m_val = _resolve_particle_qm(p)
    if !isfinite(q_val)
        return (
            ok = false, err = "Custom particle charge must be finite.",
            q = q_val, m = m_val, q2m = 0.0, r0 = Vec3(0.0, 0.0, 0.0),
            u_vec = Vec3(0.0, 0.0, 0.0), gamma0 = 1.0, b0_mag = 0.0, ke0_ev = 0.0,
        )
    end
    if !(isfinite(m_val) && m_val > 0.0)
        return (
            ok = false, err = "Custom particle mass must be positive.",
            q = q_val, m = m_val, q2m = 0.0, r0 = Vec3(0.0, 0.0, 0.0),
            u_vec = Vec3(0.0, 0.0, 0.0), gamma0 = 1.0, b0_mag = 0.0, ke0_ev = 0.0,
        )
    end
    q2m = q_val / m_val

    r0 = Vec3(p.x0, p.y0, p.z0)
    if fm.kind == FIELD_KIND_GRID && _outside_grid(r0, fm.grid)
        return (
            ok = false, err = "Initial position lies outside loaded field grid.",
            q = q_val, m = m_val, q2m = q2m, r0 = r0,
            u_vec = Vec3(0.0, 0.0, 0.0), gamma0 = 1.0, b0_mag = 0.0, ke0_ev = 0.0,
        )
    end
    e_vec0, b_vec0 = eval_eb!(fm, r0, 0.0)
    if fm.kind == FIELD_KIND_EXPR && fm.expr.domain_err
        return (
            ok = false, err = "EM field domain error at initial position.",
            q = q_val, m = m_val, q2m = q2m, r0 = r0,
            u_vec = Vec3(0.0, 0.0, 0.0), gamma0 = 1.0, b0_mag = 0.0, ke0_ev = 0.0,
        )
    end
    b0_mag = norm3(b_vec0)
    if !isfinite(b0_mag)
        return (
            ok = false, err = "B(r0) is non-finite (NaN/Inf) at initial position.",
            q = q_val, m = m_val, q2m = q2m, r0 = r0,
            u_vec = Vec3(0.0, 0.0, 0.0), gamma0 = 1.0, b0_mag = 0.0, ke0_ev = 0.0,
        )
    end
    if !isfinite3(e_vec0)
        return (
            ok = false, err = "E(r0) is non-finite (NaN/Inf) at initial position.",
            q = q_val, m = m_val, q2m = q2m, r0 = r0,
            u_vec = Vec3(0.0, 0.0, 0.0), gamma0 = 1.0, b0_mag = b0_mag, ke0_ev = 0.0,
        )
    end

    inv_c2 = inv(C_SI^2)
    gamma0 = 1.0
    u_vec = Vec3(0.0, 0.0, 0.0)

    if p.ic_mode == Int32(IC_CARTESIAN)
        v0 = Vec3(p.vx0, p.vy0, p.vz0)
        if relativistic
            v_mag = norm3(v0)
            v_cap = 0.999999 * C_SI
            v_eff = v_mag >= v_cap ? v0 * (v_cap / v_mag) : v0
            gamma0 = inv(sqrt(max(1.0e-12, 1.0 - norm2(v_eff) * inv_c2)))
            u_vec = gamma0 * v_eff
        else
            u_vec = v0
        end
    else
        ek_ev = max(p.ek_ev, 1.0e-12)
        alpha = clamp(p.pitch_deg, 0.0, 180.0) * (Float64(pi) / 180.0)
        phi = p.azim_deg * (Float64(pi) / 180.0)
        bhat = b0_mag > 1.0e-18 ? b_vec0 / b0_mag : Vec3(0.0, 0.0, 1.0)
        e1, e2 = unit_perp_vectors(bhat)
        sin_a, cos_a = sincos(alpha)
        sin_p, cos_p = sincos(phi)
        dir = cos_a * bhat + sin_a * (cos_p * e1 + sin_p * e2)
        if relativistic
            gamma0, u_mag = _energy_to_proper_speed(ek_ev, m_val)
            u_vec = u_mag * dir
        else
            v_mag = sqrt(2.0 * ek_ev * EV_SI / m_val)
            u_vec = v_mag * dir
        end
    end

    u2_0 = norm2(u_vec)
    ke0_j = relativistic ? (m_val * u2_0 / (gamma0 + 1.0)) : (0.5 * m_val * u2_0)
    ke0_ev = ke0_j / EV_SI
    return (
        ok = true, err = "",
        q = q_val, m = m_val, q2m = q2m, r0 = r0,
        u_vec = u_vec, gamma0 = gamma0, b0_mag = b0_mag, ke0_ev = ke0_ev,
    )
end

function _solve_single_custom!(
        data::TrajectoryData,
        p::ParticleSpec,
        params::SimParams,
        custom::CustomConfig,
        bc::BoundaryConfig,
        bnd::ResolvedBoundary,
        fm::FieldModel,
        sc_cfg::SolverConfig,
        length_scale::Float64,
        length_unit::String,
        energy_scale::Float64,
        energy_unit::String,
        b_scale::Float64,
        b_unit::String,
        compute_gc::Bool;
        max_pts::Int64 = Int64(1600),
        gc_max_nt::Int64 = Int64(4000),
        gc_max_pts::Int64 = Int64(800),
    )::Bool
    t0_ns = time_ns()
    data.error_msg = ""

    ic = _prepare_particle_ic(p, custom.relativistic, fm)
    if !ic.ok
        data.error_msg = ic.err
        return false
    end

    t_end = max(custom.t_end, 1.0e-9)
    omega_c = abs(ic.q2m) * ic.b0_mag
    has_gyro = omega_c > 1.0e-18
    t_gyro = has_gyro ? 2.0 * Float64(pi) * ic.gamma0 / omega_c : t_end
    spg = max(Float64(sc_cfg.steps_per_gyro), 4.0)
    dt_auto = has_gyro ? t_gyro / spg : t_end / 400.0

    res = _run_boris_with_config!(
        fm, ic.r0, ic.u_vec, ic.q2m, ic.m, t_end, dt_auto, spg, bnd,
        params.solver, custom.relativistic, sc_cfg;
        min_nt = Int64(200), max_pts = max_pts,
    )
    _validate_finite_trajectory!(data, res.ts, res.us) || return false

    data.length_unit = length_unit
    data.length_scale = length_scale
    data.energy_unit = energy_unit
    data.b_unit = b_unit
    data.t_gyro = t_gyro
    data.t_requested = t_end
    data.t_simulated = res.ts[end]
    data.dt_used = res.dt_used
    data.dt_min_used = res.dt_min_used
    data.dt_max_used = res.dt_max_used
    data.steps_taken = res.steps_taken
    data.was_adaptive = res.was_adaptive
    data.time_capped = res.capped
    data.exit_fate = res.fate
    data.boundary_snap = BoundaryConfig(
        bc.kind,
        bc.lo * length_scale,
        bc.hi * length_scale,
        bc.r_min * length_scale,
        bc.r_max * length_scale,
        bc.show_wireframe,
    )

    can_err = (fm.has_const_e || fm.zero_e || ic.q == 0.0) &&
        !(bc.kind == Int32(BC_PERIODIC_BOX) && !iszero3(fm.e_const) && ic.q != 0.0)
    _populate_common!(
        data, res.ts, res.us, res.breaks, fm, fm.e_const, ic.q, ic.m,
        length_scale, energy_scale, b_scale;
        relativistic = custom.relativistic, compute_energy_err = can_err,
    )

    if compute_gc && params.show_gc && has_gyro && res.ts[end] > 0.0 &&
            bc.kind == Int32(BC_OPEN)
        gc_dt = min(max(t_gyro, res.ts[end] / 400.0), max(res.ts[end] / 150.0, 1.0e-6))
        _trace_gc_rk4!(
            data, ic.r0, ic.u_vec, ic.q, ic.m, fm, res.ts[end], gc_dt, length_scale;
            relativistic = custom.relativistic,
            max_nt = gc_max_nt, max_pts = gc_max_pts,
        )
        _expand_bounds_for_gc!(data)
    else
        data.has_gc = false
    end

    _expand_bounds_for_boundary!(data, data.boundary_snap)
    data.solve_ms = Float64(time_ns() - t0_ns) / 1.0e6
    return true
end

function run_custom_simulation!(
        data::TrajectoryData,
        params::SimParams,
        custom::CustomConfig,
        bc::BoundaryConfig,
        fm::FieldModel;
        solver_cfg::Union{Nothing, SolverConfig} = nothing,
    )::Nothing
    data.error_msg = ""
    ok_bc, err_bc, bnd = _validate_boundary(bc, 1.0)
    if !ok_bc
        data.error_msg = err_bc
        return nothing
    end

    eff_cfg = if solver_cfg === nothing
        sc = SolverConfig()
        sc.steps_per_gyro = custom.steps_per_gyro
        sc.max_steps = custom.max_nt
        sc
    else
        solver_cfg
    end
    ok_sc, err_sc = _validate_solver_config(eff_cfg)
    if !ok_sc
        data.error_msg = err_sc
        return nothing
    end

    p = particle_from_custom(custom)
    ic = _prepare_particle_ic(p, custom.relativistic, fm)
    if !ic.ok
        data.error_msg = ic.err
        return nothing
    end

    ref_scale = max(norm3(ic.r0), bc.kind == Int32(BC_OPEN) ? 0.0 : bc.r_max)
    if bc.kind == Int32(BC_ABSORBING_BOX) ||
            bc.kind == Int32(BC_REFLECTING_BOX) ||
            bc.kind == Int32(BC_PERIODIC_BOX)
        ref_scale = max(ref_scale, norm3(bc.lo), norm3(bc.hi))
    end
    use_re = ref_scale >= 1.0e5
    length_scale = use_re ? inv(R_EARTH) : 1.0
    length_unit = use_re ? "Re" : "m"
    e_unit, e_mult = _choose_energy_unit(ic.ke0_ev)
    b_unit, b_scale = _choose_b_unit(ic.b0_mag)

    _solve_single_custom!(
        data, p, params, custom, bc, bnd, fm, eff_cfg,
        length_scale, length_unit, e_mult / EV_SI, e_unit, b_scale, b_unit, true,
    )
    return nothing
end

function run_custom_ensemble!(
        trajectories::Vector{TrajectoryData},
        traj_particle_indices::Vector{Int32},
        params::SimParams,
        custom::CustomConfig,
        particles::Vector{ParticleSpec},
        bc::BoundaryConfig,
        fm::FieldModel;
        solver_cfg::SolverConfig = SolverConfig(),
        selected_particle::Int32 = Int32(1),
    )::Tuple{Vec3, Vec3, String}
    t0_ns = time_ns()
    ok_bc, err_bc, bnd = _validate_boundary(bc, 1.0)
    if !ok_bc
        return Vec3(-1.0, -1.0, -1.0), Vec3(1.0, 1.0, 1.0), err_bc
    end
    ok_sc, err_sc = _validate_solver_config(solver_cfg)
    if !ok_sc
        return Vec3(-1.0, -1.0, -1.0), Vec3(1.0, 1.0, 1.0), err_sc
    end

    enabled_idxs = Int32[]
    for i in eachindex(particles)
        particles[i].enabled && push!(enabled_idxs, Int32(i))
    end
    if isempty(enabled_idxs)
        return Vec3(-1.0, -1.0, -1.0), Vec3(1.0, 1.0, 1.0),
            "Enable at least one particle to run."
    end

    ref_scale = bc.kind == Int32(BC_OPEN) ? 0.0 : bc.r_max
    if bc.kind == Int32(BC_ABSORBING_BOX) ||
            bc.kind == Int32(BC_REFLECTING_BOX) ||
            bc.kind == Int32(BC_PERIODIC_BOX)
        ref_scale = max(ref_scale, norm3(bc.lo), norm3(bc.hi))
    end
    max_ke0_ev = 0.0
    max_b0 = 0.0
    for idx in enabled_idxs
        ic = _prepare_particle_ic(particles[idx], custom.relativistic, fm)
        if !ic.ok
            msg = length(enabled_idxs) > 1 ?
                ("Particle #" * string(idx) * ": " * ic.err) : ic.err
            return Vec3(-1.0, -1.0, -1.0), Vec3(1.0, 1.0, 1.0), msg
        end
        ref_scale = max(ref_scale, norm3(ic.r0))
        ic.ke0_ev > max_ke0_ev && (max_ke0_ev = ic.ke0_ev)
        ic.b0_mag > max_b0 && (max_b0 = ic.b0_mag)
    end

    use_re = ref_scale >= 1.0e5
    length_scale = use_re ? inv(R_EARTH) : 1.0
    length_unit = use_re ? "Re" : "m"
    e_unit, e_mult = _choose_energy_unit(max_ke0_ev)
    energy_scale = e_mult / EV_SI
    b_unit, b_scale = _choose_b_unit(max_b0)

    n_en = length(enabled_idxs)
    staged = TrajectoryData[TrajectoryData() for _ in 1:n_en]
    max_pts_per = n_en > 4 ? Int64(800) : Int64(1600)
    gc_max_nt = n_en > 8 ? Int64(1000) : Int64(4000)
    gc_max_pts = n_en > 8 ? Int64(400) : Int64(800)
    umin = Vec3(Inf, Inf, Inf)
    umax = Vec3(-Inf, -Inf, -Inf)

    for k in 1:n_en
        p_idx = enabled_idxs[k]
        d = staged[k]
        ok_p = _solve_single_custom!(
            d, particles[p_idx], params, custom, bc, bnd, fm, solver_cfg,
            length_scale, length_unit, energy_scale, e_unit, b_scale, b_unit,
            true;
            max_pts = max_pts_per,
            gc_max_nt = gc_max_nt,
            gc_max_pts = gc_max_pts,
        )
        if !ok_p
            err_msg = n_en > 1 ?
                ("Particle #" * string(p_idx) * ": " * d.error_msg) : d.error_msg
            return Vec3(-1.0, -1.0, -1.0), Vec3(1.0, 1.0, 1.0), err_msg
        end
        if isfinite3(d.bounds_min) && isfinite3(d.bounds_max)
            umin = Vec3(
                min(umin.x, d.bounds_min.x),
                min(umin.y, d.bounds_min.y),
                min(umin.z, d.bounds_min.z),
            )
            umax = Vec3(
                max(umax.x, d.bounds_max.x),
                max(umax.y, d.bounds_max.y),
                max(umax.z, d.bounds_max.z),
            )
        end
    end

    if !(isfinite3(umin) && isfinite3(umax))
        umin = Vec3(-1.0, -1.0, -1.0)
        umax = Vec3(1.0, 1.0, 1.0)
    end
    resize!(trajectories, n_en)
    copyto!(trajectories, staged)
    resize!(traj_particle_indices, n_en)
    copyto!(traj_particle_indices, enabled_idxs)
    total_ms = Float64(time_ns() - t0_ns) / 1.0e6
    if !isempty(trajectories)
        trajectories[1].solve_ms = total_ms
    end
    return umin, umax, ""
end
