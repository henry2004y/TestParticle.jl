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
    SOLVER_VAY = Int32(4)
    SOLVER_HIGUERA_CARY = Int32(5)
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

@enum FieldSourceKind::Int32 begin
    FIELD_PRESET = Int32(1)
    FIELD_ANALYTICAL = Int32(2)
    FIELD_FILE = Int32(3)
end

@enum StepMode::Int32 begin
    STEP_FIXED = Int32(1)
    STEP_ADAPTIVE = Int32(2)
end

@enum FixedDtMode::Int32 begin
    DT_AUTO_GYRO = Int32(1)
    DT_MANUAL = Int32(2)
end

@enum BatchParamKind::Int32 begin
    BATCH_PITCH = Int32(1)
    BATCH_ENERGY = Int32(2)
    BATCH_PHASE = Int32(3)
    BATCH_X = Int32(4)
    BATCH_Y = Int32(5)
    BATCH_Z = Int32(6)
end

const FIELD_KIND_DIPOLE = Int32(1)
const FIELD_KIND_CONST = Int32(2)
const FIELD_KIND_XLINE = Int32(3)
const FIELD_KIND_CURVED = Int32(4)
const FIELD_KIND_EXPR = Int32(5)
const FIELD_KIND_GRID = Int32(6)

const SCENARIO_NAMES = String[
    "Earth Dipole",
    "ExB Drift",
    "Reconnection X-Line",
    "Curvature Drift",
]

const SOLVER_NAMES = String["Boris", "MB4", "MB6", "Vay", "HigueraCary"]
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

const FIELD_SOURCE_NAMES = String["Preset", "Analytical", "Load File"]
const STEP_MODE_NAMES = String["Fixed", "Adaptive"]
const FIXED_DT_MODE_NAMES = String["Steps/gyro", "Manual dt"]
const BATCH_PARAM_NAMES = String[
    "Pitch [deg]",
    "Energy [eV]",
    "Phase [deg]",
    "X [m]",
    "Y [m]",
    "Z [m]",
]
const COLOR_MODE_NAMES = String["Particle", "|B|"]
const PLOT_SCOPE_NAMES = String["All", "Selected"]
const EXPORT_FMT_NAMES = String["VTP (XML)", "VTK (Legacy)"]

const ANALYTICAL_TEMPLATE_NAMES = String[
    "Uniform ExB",
    "Grad-B",
    "Time Wave",
    "Mag Bottle",
]

const ANALYTICAL_TEMPLATES = String[
    """
    # Uniform crossed E and B fields (SI)
    Bz = 1.0e-8
    Ex = 5.0e-10
    """,
    """
    # Grad-B magnetic field along +y (SI)
    Bz = 1.0e-8 * (1.0 + 0.15 * y)
    """,
    """
    # Time-dependent wave field (x, y, z, t)
    Bz = 1.0e-8 * (1.0 + 0.25 * sin(0.5 * t))
    Ex = 2.0e-9 * cos(0.5 * t)
    """,
    """
    # Axisymmetric magnetic bottle (SI)
    L = 2.0
    b0 = 1.0e-8
    Bx = -b0 * x * z / L^2
    By = -b0 * y * z / L^2
    Bz = b0 * (1.0 + (z / L)^2)
    """,
]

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

mutable struct GridField3D
    xs::Vector{Float64}
    ys::Vector{Float64}
    zs::Vector{Float64}
    bx::Vector{Float64}
    by::Vector{Float64}
    bz::Vector{Float64}
    ex::Vector{Float64}
    ey::Vector{Float64}
    ez::Vector{Float64}
    nx::Int32
    ny::Int32
    nz::Int32
    has_e::Bool
    cubic::Bool
    lo::Vec3
    hi::Vec3
    is_uniform::Bool
    b_min::Float64
    b_max::Float64
    e_min::Float64
    e_max::Float64
end

function GridField3D()
    return GridField3D(
        Float64[0.0], Float64[0.0], Float64[0.0],
        Float64[0.0], Float64[0.0], Float64[0.0],
        Float64[0.0], Float64[0.0], Float64[0.0],
        Int32(1), Int32(1), Int32(1),
        false,
        false,
        Vec3(-4.0, -4.0, -4.0),
        Vec3(4.0, 4.0, 4.0),
        true,
        0.0,
        0.0,
        0.0,
        0.0,
    )
end

mutable struct FieldModel
    source::Int32
    kind::Int32
    e_const::Vec3
    b_const::Vec3
    b0::Float64
    bn::Float64
    length_m::Float64
    has_const_e::Bool
    zero_e::Bool
    expr::ExprProgram
    grid::GridField3D
    summary::String
    error_msg::String
    has_grid_bounds::Bool
    grid_lo::Vec3
    grid_hi::Vec3
end

const ActiveFieldBundle = FieldModel

@inline function _dipole_b(r::Vec3)::Vec3
    r2 = max(norm2(r), 1.0)
    r_mag = sqrt(r2)
    inv_r3 = inv(r2 * r_mag)
    inv_r5 = inv_r3 / r2
    mdotr = dot3(BMOMENT_EARTH, r)
    return MU0_OVER_4PI * (3.0 * mdotr * inv_r5 * r - BMOMENT_EARTH * inv_r3)
end

@inline function _xline_b(r::Vec3, b0::Float64, bn::Float64, l::Float64)::Vec3
    return Vec3(b0 * tanh(r.z / l), 0.0, bn * r.x / l)
end

@inline function _curved_b(r::Vec3, b0::Float64)::Vec3
    rho2 = max(muladd(r.x, r.x, r.y * r.y), 1.0e-12)
    scale = b0 / rho2
    return Vec3(r.y * scale, -r.x * scale, 0.0)
end

@inline function _find_cell_u(
        coords::Vector{Float64}, q::Float64,
    )::Tuple{Bool, Int, Float64}
    n = length(coords)
    n == 1 && return true, 1, 0.0
    @inbounds begin
        q < coords[1] && return false, 1, 0.0
        q > coords[n] && return false, n - 1, 1.0
        lo = 1
        hi = n - 1
        while lo <= hi
            mid = (lo + hi) >>> 1
            if q < coords[mid]
                hi = mid - 1
            elseif q > coords[mid + 1]
                lo = mid + 1
            else
                denom = coords[mid + 1] - coords[mid]
                u = denom > 0.0 ? (q - coords[mid]) / denom : 0.0
                return true, mid, u
            end
        end
    end
    return false, 1, 0.0
end

@inline function _axis_stencil_1d(
        coords::Vector{Float64}, q::Float64, cubic::Bool,
    )::Tuple{Bool, Int, Int, Int, Int, Float64, Float64, Float64, Float64}
    n = length(coords)
    n == 1 && return true, 1, 1, 1, 1, 1.0, 0.0, 0.0, 0.0
    ok, i0, u = _find_cell_u(coords, q)
    ok || return false, 1, 1, 1, 1, 0.0, 0.0, 0.0, 0.0
    if !cubic || n == 2
        return true, i0, i0 + 1, 1, 1, 1.0 - u, u, 0.0, 0.0
    end
    im1 = max(i0 - 1, 1)
    ip1 = i0 + 1
    ip2 = min(i0 + 2, n)
    @inbounds begin
        h1 = coords[ip1] - coords[i0]
        h0 = i0 > 1 ? coords[i0] - coords[im1] : 0.0
        h2 = ip1 < n ? coords[ip2] - coords[ip1] : 0.0
    end
    u2 = u * u
    u3 = u2 * u
    h00 = 2.0 * u3 - 3.0 * u2 + 1.0
    h10 = u3 - 2.0 * u2 + u
    h01 = -2.0 * u3 + 3.0 * u2
    h11 = u3 - u2
    if i0 > 1
        a0 = -h1 / (h0 * (h0 + h1))
        a1 = (h1 - h0) / (h0 * h1)
        a2 = h0 / (h1 * (h0 + h1))
    else
        a0 = 0.0
        a1 = -1.0 / h1
        a2 = 1.0 / h1
    end
    if ip1 < n
        b1 = -h2 / (h1 * (h1 + h2))
        b2 = (h2 - h1) / (h1 * h2)
        b3 = h1 / (h2 * (h1 + h2))
    else
        b1 = -1.0 / h1
        b2 = 1.0 / h1
        b3 = 0.0
    end
    w0 = h10 * h1 * a0
    w1 = h00 + h10 * h1 * a1 + h11 * h1 * b1
    w2 = h01 + h10 * h1 * a2 + h11 * h1 * b2
    w3 = h11 * h1 * b3
    return true, im1, i0, ip1, ip2, w0, w1, w2, w3
end

function _eval_grid_eb(g::GridField3D, r::Vec3)::Tuple{Vec3, Vec3}
    okx, ix0, ix1, ix2, ix3, wx0, wx1, wx2, wx3 = _axis_stencil_1d(g.xs, r.x, g.cubic)
    okx || return Vec3(NaN, NaN, NaN), Vec3(NaN, NaN, NaN)
    oky, iy0, iy1, iy2, iy3, wy0, wy1, wy2, wy3 = _axis_stencil_1d(g.ys, r.y, g.cubic)
    oky || return Vec3(NaN, NaN, NaN), Vec3(NaN, NaN, NaN)
    okz, iz0, iz1, iz2, iz3, wz0, wz1, wz2, wz3 = _axis_stencil_1d(g.zs, r.z, g.cubic)
    okz || return Vec3(NaN, NaN, NaN), Vec3(NaN, NaN, NaN)

    nx = Int(g.nx)
    nxy = nx * Int(g.ny)
    ixs = (ix0, ix1, ix2, ix3)
    iys = (iy0, iy1, iy2, iy3)
    izs = (iz0, iz1, iz2, iz3)
    wxs = (wx0, wx1, wx2, wx3)
    wys = (wy0, wy1, wy2, wy3)
    wzs = (wz0, wz1, wz2, wz3)

    bx = 0.0; by = 0.0; bz = 0.0
    ex = 0.0; ey = 0.0; ez = 0.0
    has_e = g.has_e
    kx_max = g.cubic && nx > 2 ? 4 : (nx == 1 ? 1 : 2)
    ky_max = g.cubic && Int(g.ny) > 2 ? 4 : (g.ny == Int32(1) ? 1 : 2)
    kz_max = g.cubic && Int(g.nz) > 2 ? 4 : (g.nz == Int32(1) ? 1 : 2)

    @inbounds for kz in 1:kz_max
        wz = wzs[kz]
        z_off = (izs[kz] - 1) * nxy
        for ky in 1:ky_max
            wyz = wz * wys[ky]
            yz_off = z_off + (iys[ky] - 1) * nx
            for kx in 1:kx_max
                w = wyz * wxs[kx]
                idx = yz_off + ixs[kx]
                bx = muladd(w, g.bx[idx], bx)
                by = muladd(w, g.by[idx], by)
                bz = muladd(w, g.bz[idx], bz)
                if has_e
                    ex = muladd(w, g.ex[idx], ex)
                    ey = muladd(w, g.ey[idx], ey)
                    ez = muladd(w, g.ez[idx], ez)
                end
            end
        end
    end
    e_vec = has_e ? Vec3(ex, ey, ez) : Vec3(0.0, 0.0, 0.0)
    return e_vec, Vec3(bx, by, bz)
end

@inline function eval_eb!(fm::FieldModel, r::Vec3, t::Float64)::Tuple{Vec3, Vec3}
    k = fm.kind
    if k == FIELD_KIND_DIPOLE
        return Vec3(0.0, 0.0, 0.0), _dipole_b(r)
    elseif k == FIELD_KIND_CONST
        return fm.e_const, fm.b_const
    elseif k == FIELD_KIND_XLINE
        return fm.e_const, _xline_b(r, fm.b0, fm.bn, fm.length_m)
    elseif k == FIELD_KIND_CURVED
        return Vec3(0.0, 0.0, 0.0), _curved_b(r, fm.b0)
    elseif k == FIELD_KIND_EXPR
        return eval_expr_eb!(fm.expr, r, t)
    else
        return _eval_grid_eb(fm.grid, r)
    end
end

function preset_field_bundle(scenario::Int32, params::SimParams)::FieldModel
    idx = clamp(Int(scenario), 1, length(SCENARIO_NAMES))
    sum_str = "Preset: " * SCENARIO_NAMES[idx]
    if scenario == Int32(SCENARIO_DIPOLE)
        return FieldModel(
            Int32(FIELD_PRESET), FIELD_KIND_DIPOLE,
            Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0), 0.0, 0.0, 1.0,
            true, true, ExprProgram(), GridField3D(),
            sum_str, "", false, Vec3(-4.0, -4.0, -4.0), Vec3(4.0, 4.0, 4.0),
        )
    elseif scenario == Int32(SCENARIO_EXB)
        ex_nv = clamp(params.p1, 0.0, 8.0)
        bz_nt = clamp(params.p2, 5.0, 25.0)
        e0 = Vec3(ex_nv * 1.0e-9, 0.0, 0.0)
        b0 = Vec3(0.0, 0.0, bz_nt * 1.0e-9)
        return FieldModel(
            Int32(FIELD_PRESET), FIELD_KIND_CONST,
            e0, b0, 0.0, 0.0, 1.0,
            true, false, ExprProgram(), GridField3D(),
            sum_str, "", false, Vec3(-4.0, -4.0, -4.0), Vec3(4.0, 4.0, 4.0),
        )
    elseif scenario == Int32(SCENARIO_XLINE)
        ey_mv = clamp(params.p2, 0.0, 0.5)
        bn_nt = clamp(params.p3, 0.2, 4.0)
        l_m = 0.5 * R_EARTH
        e0 = Vec3(0.0, ey_mv * 1.0e-3, 0.0)
        return FieldModel(
            Int32(FIELD_PRESET), FIELD_KIND_XLINE,
            e0, Vec3(0.0, 0.0, 0.0), 20.0e-9, bn_nt * 1.0e-9, l_m,
            true, false, ExprProgram(), GridField3D(),
            sum_str, "", false, Vec3(-4.0, -4.0, -4.0), Vec3(4.0, 4.0, 4.0),
        )
    else
        b0_nt = clamp(params.p1, 5.0, 25.0)
        return FieldModel(
            Int32(FIELD_PRESET), FIELD_KIND_CURVED,
            Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0), b0_nt * 1.0e-9, 0.0, 1.0,
            true, true, ExprProgram(), GridField3D(),
            sum_str, "", false, Vec3(-4.0, -4.0, -4.0), Vec3(4.0, 4.0, 4.0),
        )
    end
end

function _error_field_bundle(source::Int32, msg::String)::FieldModel
    return FieldModel(
        source, FIELD_KIND_CONST,
        Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0), 0.0, 0.0, 1.0,
        false, true, ExprProgram(), GridField3D(),
        "Field error", msg, false, Vec3(-4.0, -4.0, -4.0), Vec3(4.0, 4.0, 4.0),
    )
end

function compile_analytical_fields(
        code::String;
        source::Int32 = Int32(FIELD_ANALYTICAL),
        summary_prefix::String = "Analytical",
    )::FieldModel
    ok, err, prog = compile_expr_program(code)
    ok || return _error_field_bundle(source, err)
    kind_str = prog.is_time_dep ? "time-dependent" : "static"
    return FieldModel(
        source, FIELD_KIND_EXPR,
        Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0), 0.0, 0.0, 1.0,
        false, !prog.has_e, prog, GridField3D(),
        summary_prefix * " (" * kind_str * ")", "",
        false, Vec3(-4.0, -4.0, -4.0), Vec3(4.0, 4.0, 4.0),
    )
end

function _validate_grid_axes(
        xs::Vector{Float64}, ys::Vector{Float64}, zs::Vector{Float64},
    )::String
    for (lbl, ax) in (("x", xs), ("y", ys), ("z", zs))
        isempty(ax) && return "Grid axis $lbl cannot be empty."
        @inbounds for i in eachindex(ax)
            isfinite(ax[i]) || return "Grid axis $lbl contains NaN/Inf."
            if i > 1 && ax[i] <= ax[i - 1]
                return "Grid axis $lbl must be strictly increasing."
            end
        end
    end
    return ""
end

function _is_uniform_axis(coords::Vector{Float64})::Bool
    n = length(coords)
    n <= 2 && return true
    d0 = coords[2] - coords[1]
    tol = max(abs(d0) * 1.0e-5, 1.0e-12)
    @inbounds for i in 2:(n - 1)
        abs((coords[i + 1] - coords[i]) - d0) > tol && return false
    end
    return true
end

function _vec_mag_extrema(
        vx::Vector{Float64}, vy::Vector{Float64}, vz::Vector{Float64},
    )::Tuple{Float64, Float64}
    vmin = Inf
    vmax = -Inf
    @inbounds for i in eachindex(vx, vy, vz)
        m = hypot(vx[i], vy[i], vz[i])
        if isfinite(m)
            m < vmin && (vmin = m)
            m > vmax && (vmax = m)
        end
    end
    isfinite(vmin) || return 0.0, 0.0
    return vmin, vmax
end

function _grid_field_bundle(
        fname::String,
        xs::Vector{Float64},
        ys::Vector{Float64},
        zs::Vector{Float64},
        bx::Vector{Float64},
        by::Vector{Float64},
        bz::Vector{Float64},
        ex::Vector{Float64},
        ey::Vector{Float64},
        ez::Vector{Float64},
        has_e::Bool,
        order::Int,
    )::FieldModel
    err = _validate_grid_axes(xs, ys, zs)
    isempty(err) || return _error_field_bundle(Int32(FIELD_FILE), err)
    nx = length(xs); ny = length(ys); nz = length(zs)
    npts = nx * ny * nz
    if length(bx) != npts || length(by) != npts || length(bz) != npts
        return _error_field_bundle(Int32(FIELD_FILE), "Magnetic field size mismatch.")
    end
    if has_e && (length(ex) != npts || length(ey) != npts || length(ez) != npts)
        return _error_field_bundle(Int32(FIELD_FILE), "Electric field size mismatch.")
    end
    glo = Vec3(xs[1], ys[1], zs[1])
    ghi = Vec3(xs[end], ys[end], zs[end])
    is_uni = _is_uniform_axis(xs) && _is_uniform_axis(ys) && _is_uniform_axis(zs)
    b_min, b_max = _vec_mag_extrema(bx, by, bz)
    e_min, e_max = has_e ? _vec_mag_extrema(ex, ey, ez) : (0.0, 0.0)
    grid = GridField3D(
        xs, ys, zs, bx, by, bz, ex, ey, ez,
        Int32(nx), Int32(ny), Int32(nz),
        has_e, order == 3, glo, ghi,
        is_uni, b_min, b_max, e_min, e_max,
    )
    dim_str = "$(nx)x$(ny)x$(nz)"
    ord_str = order == 3 ? "cubic" : "linear"
    return FieldModel(
        Int32(FIELD_FILE), FIELD_KIND_GRID,
        Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0), 0.0, 0.0, 1.0,
        false, !has_e, ExprProgram(), grid,
        "Grid: $fname ($dim_str, $ord_str)", "",
        true, glo, ghi,
    )
end

function write_sample_field(path::String)::String
    nx = 25; ny = 25; nz = 25
    xs = collect(range(-4.0, 4.0; length = nx))
    ys = collect(range(-4.0, 4.0; length = ny))
    zs = collect(range(-4.0, 4.0; length = nz))
    npts = nx * ny * nz
    bx = Vector{Float64}(undef, npts)
    by = Vector{Float64}(undef, npts)
    bz = Vector{Float64}(undef, npts)
    b0 = 1.0e-8
    l = 2.0
    idx = 0
    @inbounds for k in 1:nz, j in 1:ny, i in 1:nx
        idx += 1
        xi, yj, zk = xs[i], ys[j], zs[k]
        bx[idx] = -b0 * xi * zk / (l^2)
        by[idx] = -b0 * yj * zk / (l^2)
        bz[idx] = b0 * (1.0 + (zk / l)^2)
    end
    return write_vtk(path, xs, ys, zs, bx, by, bz)
end

function load_field_file(path::String; order::Int = 1)::FieldModel
    clean_path = String(strip(path))
    isempty(clean_path) && return _error_field_bundle(
        Int32(FIELD_FILE), "Enter a .vtk, .vti, .vtr, or .field path.",
    )
    isfile(clean_path) || return _error_field_bundle(
        Int32(FIELD_FILE), "File not found: " * clean_path,
    )
    lower = lowercase(clean_path)
    fname = basename(clean_path)
    if endswith(lower, ".field") || endswith(lower, ".txt")
        code = read(clean_path, String)
        return compile_analytical_fields(
            code; source = Int32(FIELD_FILE), summary_prefix = "File: " * fname,
        )
    elseif endswith(lower, ".vtk")
        bytes = read(clean_path)
        return _load_vtk_bytes(bytes, fname, order)
    elseif endswith(lower, ".vti") || endswith(lower, ".vtr")
        bytes = read(clean_path)
        return _load_vtx_bytes(bytes, fname, order)
    end
    return _error_field_bundle(
        Int32(FIELD_FILE),
        "Unsupported extension (expected .vtk, .vti, .vtr, or .field).",
    )
end

function sample_field_slice!(
        mat::Matrix{Float64},
        fm::FieldModel,
        bmin::Vec3,
        bmax::Vec3,
        unit_to_si::Float64,
        plane::Int32,
        slice_frac::Float64,
        qty::Int32,
        t::Float64,
        val_scale::Float64,
    )::Bool
    nrows, ncols = size(mat)
    (nrows == 0 || ncols == 0) && return true

    s = clamp(slice_frac, 0.0, 1.0)
    x0, y0, z0 = bmin.x, bmin.y, bmin.z
    x1 = max(bmax.x, x0 + 1.0e-6)
    y1 = max(bmax.y, y0 + 1.0e-6)
    z1 = max(bmax.z, z0 + 1.0e-6)

    @inbounds for row in 1:nrows
        fv = 1.0 - Float64(row - 1) / Float64(max(nrows - 1, 1))
        for col in 1:ncols
            fu = Float64(col - 1) / Float64(max(ncols - 1, 1))
            r_disp = if plane == Int32(1)
                Vec3(x0 + fu * (x1 - x0), y0 + fv * (y1 - y0), z0 + s * (z1 - z0))
            elseif plane == Int32(2)
                Vec3(x0 + fu * (x1 - x0), y0 + s * (y1 - y0), z0 + fv * (z1 - z0))
            else
                Vec3(x0 + s * (x1 - x0), y0 + fu * (y1 - y0), z0 + fv * (z1 - z0))
            end
            r_si = r_disp * unit_to_si
            e_vec, b_vec = eval_eb!(fm, r_si, t)
            if fm.kind == FIELD_KIND_EXPR && fm.expr.domain_err
                return false
            end
            v = qty == Int32(2) ? e_vec : b_vec
            mag = norm3(v) * val_scale
            mat[row, col] = isfinite(mag) ? mag : 0.0
        end
    end
    return true
end
