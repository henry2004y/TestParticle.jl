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

@enum FieldSourceKind::Int32 begin
    FIELD_PRESET = Int32(1)
    FIELD_ANALYTICAL = Int32(2)
    FIELD_FILE = Int32(3)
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

const FIELD_SOURCE_NAMES = String["Preset", "Analytical", "Load File"]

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

@inline function _read_le_u32(bytes::Vector{UInt8}, off::Int)::UInt32
    return UInt32(bytes[off]) |
        (UInt32(bytes[off + 1]) << 8) |
        (UInt32(bytes[off + 2]) << 16) |
        (UInt32(bytes[off + 3]) << 24)
end

@inline function _read_le_u64(bytes::Vector{UInt8}, off::Int)::UInt64
    lo = UInt64(_read_le_u32(bytes, off))
    hi = UInt64(_read_le_u32(bytes, off + 4))
    return lo | (hi << 32)
end

@inline function _read_le_f64(bytes::Vector{UInt8}, off::Int)::Float64
    return reinterpret(Float64, _read_le_u64(bytes, off))
end

@inline function _read_be_f32(bytes::Vector{UInt8}, off::Int)::Float64
    u = (UInt32(bytes[off]) << 24) |
        (UInt32(bytes[off + 1]) << 16) |
        (UInt32(bytes[off + 2]) << 8) |
        UInt32(bytes[off + 3])
    return Float64(reinterpret(Float32, u))
end

@inline function _read_be_f64(bytes::Vector{UInt8}, off::Int)::Float64
    u = (UInt64(bytes[off]) << 56) |
        (UInt64(bytes[off + 1]) << 48) |
        (UInt64(bytes[off + 2]) << 40) |
        (UInt64(bytes[off + 3]) << 32) |
        (UInt64(bytes[off + 4]) << 24) |
        (UInt64(bytes[off + 5]) << 16) |
        (UInt64(bytes[off + 6]) << 8) |
        UInt64(bytes[off + 7])
    return reinterpret(Float64, u)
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
    grid = GridField3D(
        xs, ys, zs, bx, by, bz, ex, ey, ez,
        Int32(nx), Int32(ny), Int32(nz),
        has_e, order == 3, glo, ghi,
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

function _load_tpfield_bytes(bytes::Vector{UInt8}, fname::String, order::Int)::FieldModel
    length(bytes) < 24 &&
        return _error_field_bundle(Int32(FIELD_FILE), "File too small for .tpfield header.")
    if bytes[1] != UInt8('T') || bytes[2] != UInt8('P') ||
            bytes[3] != UInt8('F') || bytes[4] != UInt8('D')
        return _error_field_bundle(Int32(FIELD_FILE), "Invalid .tpfield magic header.")
    end
    ver = _read_le_u32(bytes, 5)
    ver == UInt32(1) ||
        return _error_field_bundle(Int32(FIELD_FILE), "Unsupported .tpfield version.")
    flags = _read_le_u32(bytes, 9)
    has_e = (flags & UInt32(1)) != UInt32(0)
    nx = Int(reinterpret(Int32, _read_le_u32(bytes, 13)))
    ny = Int(reinterpret(Int32, _read_le_u32(bytes, 17)))
    nz = Int(reinterpret(Int32, _read_le_u32(bytes, 21)))
    if nx < 1 || ny < 1 || nz < 1 || nx * ny * nz > 64_000_000
        return _error_field_bundle(Int32(FIELD_FILE), "Invalid .tpfield grid dimensions.")
    end
    npts = nx * ny * nz
    nfields = has_e ? 6 : 3
    expected = 24 + 8 * (nx + ny + nz + nfields * npts)
    length(bytes) >= expected ||
        return _error_field_bundle(Int32(FIELD_FILE), "Truncated .tpfield data payload.")

    pos = 25
    xs = Vector{Float64}(undef, nx)
    ys = Vector{Float64}(undef, ny)
    zs = Vector{Float64}(undef, nz)
    @inbounds for i in 1:nx
        xs[i] = _read_le_f64(bytes, pos); pos += 8
    end
    @inbounds for j in 1:ny
        ys[j] = _read_le_f64(bytes, pos); pos += 8
    end
    @inbounds for k in 1:nz
        zs[k] = _read_le_f64(bytes, pos); pos += 8
    end
    bx = Vector{Float64}(undef, npts)
    by = Vector{Float64}(undef, npts)
    bz = Vector{Float64}(undef, npts)
    @inbounds for i in 1:npts
        bx[i] = _read_le_f64(bytes, pos)
        by[i] = _read_le_f64(bytes, pos + 8)
        bz[i] = _read_le_f64(bytes, pos + 16)
        pos += 24
    end
    ex = Float64[]; ey = Float64[]; ez = Float64[]
    if has_e
        resize!(ex, npts); resize!(ey, npts); resize!(ez, npts)
        @inbounds for i in 1:npts
            ex[i] = _read_le_f64(bytes, pos)
            ey[i] = _read_le_f64(bytes, pos + 8)
            ez[i] = _read_le_f64(bytes, pos + 16)
            pos += 24
        end
    end
    return _grid_field_bundle(fname, xs, ys, zs, bx, by, bz, ex, ey, ez, has_e, order)
end

function _next_line_span(bytes::Vector{UInt8}, pos::Int)::Tuple{Int, Int, Int}
    n = length(bytes)
    pos > n && return 1, 0, pos
    stop_i = pos
    while stop_i <= n && bytes[stop_i] != UInt8('\n')
        stop_i += 1
    end
    line_end = stop_i - 1
    while line_end >= pos && bytes[line_end] == UInt8('\r')
        line_end -= 1
    end
    return pos, line_end, min(stop_i + 1, n + 1)
end

function _vtk_line_str(bytes::Vector{UInt8}, a::Int, b::Int)::String
    b < a && return ""
    return String(bytes[a:b])
end

function _vtk_read_floats_ascii!(
        out::Vector{Float64}, bytes::Vector{UInt8}, pos::Int, count::Int,
    )::Tuple{Bool, Int}
    n = length(bytes)
    idx = 1
    i = pos
    resize!(out, count)
    while idx <= count
        while i <= n && (
                bytes[i] == UInt8(' ') || bytes[i] == UInt8('\t') ||
                    bytes[i] == UInt8('\r') || bytes[i] == UInt8('\n')
            )
            i += 1
        end
        i > n && return false, i
        start_i = i
        while i <= n && bytes[i] != UInt8(' ') && bytes[i] != UInt8('\t') &&
                bytes[i] != UInt8('\r') && bytes[i] != UInt8('\n')
            i += 1
        end
        tok = String(bytes[start_i:(i - 1)])
        v = tryparse(Float64, tok)
        v === nothing && return false, i
        @inbounds out[idx] = v
        idx += 1
    end
    return true, i
end

function _vtk_read_floats_bin!(
        out::Vector{Float64}, bytes::Vector{UInt8}, pos::Int, count::Int, is_f64::Bool,
    )::Tuple{Bool, Int}
    stride = is_f64 ? 8 : 4
    nbytes = count * stride
    pos + nbytes - 1 <= length(bytes) || return false, pos
    resize!(out, count)
    off = pos
    if is_f64
        @inbounds for i in 1:count
            out[i] = _read_be_f64(bytes, off)
            off += 8
        end
    else
        @inbounds for i in 1:count
            out[i] = _read_be_f32(bytes, off)
            off += 4
        end
    end
    return true, off
end

function _vtk_read_floats!(
        out::Vector{Float64},
        bytes::Vector{UInt8},
        pos::Int,
        count::Int,
        is_binary::Bool,
        is_f64::Bool,
    )::Tuple{Bool, Int}
    if is_binary
        ok, next_p = _vtk_read_floats_bin!(out, bytes, pos, count, is_f64)
        return ok, next_p
    end
    return _vtk_read_floats_ascii!(out, bytes, pos, count)
end

function _load_vtk_bytes(bytes::Vector{UInt8}, fname::String, order::Int)::FieldModel
    pos = 1
    n = length(bytes)
    a, b, pos = _next_line_span(bytes, pos)
    startswith(_vtk_line_str(bytes, a, b), "# vtk DataFile") ||
        return _error_field_bundle(Int32(FIELD_FILE), "Missing VTK header line.")
    _, _, pos = _next_line_span(bytes, pos) # title
    a, b, pos = _next_line_span(bytes, pos)
    fmt = uppercase(strip(_vtk_line_str(bytes, a, b)))
    is_binary = fmt == "BINARY"
    (is_binary || fmt == "ASCII") ||
        return _error_field_bundle(Int32(FIELD_FILE), "VTK must be ASCII or BINARY.")

    xs = Float64[]; ys = Float64[]; zs = Float64[]
    nx = 0; ny = 0; nz = 0
    origin = Vec3(0.0, 0.0, 0.0)
    spacing = Vec3(1.0, 1.0, 1.0)
    has_dims = false
    has_origin = false
    has_spacing = false
    is_rectilinear = false
    got_x = false; got_y = false; got_z = false
    n_point_data = 0

    bx = Float64[]; by = Float64[]; bz = Float64[]
    ex = Float64[]; ey = Float64[]; ez = Float64[]
    has_b = false; has_e = false
    bx_s = Float64[]; by_s = Float64[]; bz_s = Float64[]
    ex_s = Float64[]; ey_s = Float64[]; ez_s = Float64[]

    while pos <= n
        a, b, pos = _next_line_span(bytes, pos)
        line = strip(_vtk_line_str(bytes, a, b))
        isempty(line) && continue
        parts = split(line)
        kw = uppercase(String(parts[1]))

        if kw == "DATASET" && length(parts) >= 2
            ds = uppercase(String(parts[2]))
            if ds == "RECTILINEAR_GRID"
                is_rectilinear = true
            elseif ds == "STRUCTURED_POINTS"
                is_rectilinear = false
            else
                return _error_field_bundle(
                    Int32(FIELD_FILE),
                    "Unsupported VTK DATASET (need STRUCTURED_POINTS or RECTILINEAR_GRID).",
                )
            end
        elseif kw == "DIMENSIONS" && length(parts) >= 4
            dx = tryparse(Int, parts[2])
            dy = tryparse(Int, parts[3])
            dz = tryparse(Int, parts[4])
            (
                dx === nothing || dy === nothing || dz === nothing ||
                    dx < 1 || dy < 1 || dz < 1
            ) &&
                return _error_field_bundle(Int32(FIELD_FILE), "Invalid VTK DIMENSIONS.")
            nx = dx; ny = dy; nz = dz
            has_dims = true
        elseif kw == "ORIGIN" && length(parts) >= 4
            ox = tryparse(Float64, parts[2])
            oy = tryparse(Float64, parts[3])
            oz = tryparse(Float64, parts[4])
            (ox === nothing || oy === nothing || oz === nothing) &&
                return _error_field_bundle(Int32(FIELD_FILE), "Invalid VTK ORIGIN.")
            origin = Vec3(ox, oy, oz)
            has_origin = true
        elseif kw == "SPACING" && length(parts) >= 4
            sx = tryparse(Float64, parts[2])
            sy = tryparse(Float64, parts[3])
            sz = tryparse(Float64, parts[4])
            (sx === nothing || sy === nothing || sz === nothing) &&
                return _error_field_bundle(Int32(FIELD_FILE), "Invalid VTK SPACING.")
            spacing = Vec3(sx, sy, sz)
            has_spacing = true
        elseif kw == "X_COORDINATES" && length(parts) >= 3
            cnt = tryparse(Int, parts[2])
            cnt === nothing && return _error_field_bundle(
                Int32(FIELD_FILE), "Invalid X_COORDINATES count.",
            )
            is_f64 = uppercase(String(parts[3])) == "DOUBLE"
            ok, pos = _vtk_read_floats!(xs, bytes, pos, cnt, is_binary, is_f64)
            ok || return _error_field_bundle(
                Int32(FIELD_FILE), "Failed reading X_COORDINATES.",
            )
            got_x = true
        elseif kw == "Y_COORDINATES" && length(parts) >= 3
            cnt = tryparse(Int, parts[2])
            cnt === nothing && return _error_field_bundle(
                Int32(FIELD_FILE), "Invalid Y_COORDINATES count.",
            )
            is_f64 = uppercase(String(parts[3])) == "DOUBLE"
            ok, pos = _vtk_read_floats!(ys, bytes, pos, cnt, is_binary, is_f64)
            ok || return _error_field_bundle(
                Int32(FIELD_FILE), "Failed reading Y_COORDINATES.",
            )
            got_y = true
        elseif kw == "Z_COORDINATES" && length(parts) >= 3
            cnt = tryparse(Int, parts[2])
            cnt === nothing && return _error_field_bundle(
                Int32(FIELD_FILE), "Invalid Z_COORDINATES count.",
            )
            is_f64 = uppercase(String(parts[3])) == "DOUBLE"
            ok, pos = _vtk_read_floats!(zs, bytes, pos, cnt, is_binary, is_f64)
            ok || return _error_field_bundle(
                Int32(FIELD_FILE), "Failed reading Z_COORDINATES.",
            )
            got_z = true
        elseif kw == "POINT_DATA" && length(parts) >= 2
            np = tryparse(Int, parts[2])
            np === nothing &&
                return _error_field_bundle(Int32(FIELD_FILE), "Invalid POINT_DATA count.")
            n_point_data = np
        elseif kw == "VECTORS" && length(parts) >= 3
            has_dims || return _error_field_bundle(
                Int32(FIELD_FILE), "VECTORS before DIMENSIONS.",
            )
            npts = n_point_data > 0 ? n_point_data : nx * ny * nz
            is_f64 = uppercase(String(parts[3])) == "DOUBLE"
            raw = Float64[]
            ok, pos = _vtk_read_floats!(raw, bytes, pos, 3 * npts, is_binary, is_f64)
            ok || return _error_field_bundle(Int32(FIELD_FILE), "Failed reading VECTORS.")
            vname = lowercase(String(parts[2]))
            vx = Vector{Float64}(undef, npts)
            vy = Vector{Float64}(undef, npts)
            vz = Vector{Float64}(undef, npts)
            @inbounds for i in 1:npts
                j = 3 * (i - 1)
                vx[i] = raw[j + 1]; vy[i] = raw[j + 2]; vz[i] = raw[j + 3]
            end
            if vname == "b" || vname == "bfield" ||
                    (!has_b && vname != "e" && vname != "efield")
                bx = vx; by = vy; bz = vz; has_b = true
            elseif vname == "e" || vname == "efield"
                ex = vx; ey = vy; ez = vz; has_e = true
            end
        elseif kw == "SCALARS" && length(parts) >= 3
            has_dims || return _error_field_bundle(
                Int32(FIELD_FILE), "SCALARS before DIMENSIONS.",
            )
            npts = n_point_data > 0 ? n_point_data : nx * ny * nz
            is_f64 = uppercase(String(parts[3])) == "DOUBLE"
            sname = String(parts[2])
            # Optional LOOKUP_TABLE line
            la, lb, lpos = _next_line_span(bytes, pos)
            if startswith(uppercase(strip(_vtk_line_str(bytes, la, lb))), "LOOKUP_TABLE")
                pos = lpos
            end
            vals = Float64[]
            ok, pos = _vtk_read_floats!(vals, bytes, pos, npts, is_binary, is_f64)
            ok || return _error_field_bundle(
                Int32(FIELD_FILE), "Failed reading SCALARS $sname.",
            )
            ls = lowercase(sname)
            ls == "bx" && (bx_s = vals)
            ls == "by" && (by_s = vals)
            ls == "bz" && (bz_s = vals)
            ls == "ex" && (ex_s = vals)
            ls == "ey" && (ey_s = vals)
            ls == "ez" && (ez_s = vals)
        end
    end

    has_dims || return _error_field_bundle(Int32(FIELD_FILE), "VTK missing DIMENSIONS.")
    if is_rectilinear
        (got_x && got_y && got_z) ||
            return _error_field_bundle(Int32(FIELD_FILE), "RECTILINEAR_GRID missing axes.")
    else
        (has_origin && has_spacing) || return _error_field_bundle(
            Int32(FIELD_FILE), "STRUCTURED_POINTS missing ORIGIN/SPACING.",
        )
        xs = [origin.x + Float64(i - 1) * spacing.x for i in 1:nx]
        ys = [origin.y + Float64(j - 1) * spacing.y for j in 1:ny]
        zs = [origin.z + Float64(k - 1) * spacing.z for k in 1:nz]
    end

    if !has_b && !isempty(bx_s) && !isempty(by_s) && !isempty(bz_s)
        bx = bx_s; by = by_s; bz = bz_s; has_b = true
    end
    has_b || return _error_field_bundle(Int32(FIELD_FILE), "VTK missing B field data.")
    if !has_e && !isempty(ex_s) && !isempty(ey_s) && !isempty(ez_s)
        ex = ex_s; ey = ey_s; ez = ez_s; has_e = true
    end
    return _grid_field_bundle(fname, xs, ys, zs, bx, by, bz, ex, ey, ez, has_e, order)
end

function write_tpfield(
        path::String,
        xs::Vector{Float64},
        ys::Vector{Float64},
        zs::Vector{Float64},
        bx::Vector{Float64},
        by::Vector{Float64},
        bz::Vector{Float64};
        ex::Vector{Float64} = Float64[],
        ey::Vector{Float64} = Float64[],
        ez::Vector{Float64} = Float64[],
    )::String
    axis_err = _validate_grid_axes(xs, ys, zs)
    isempty(axis_err) || throw(ArgumentError(axis_err))
    npts = length(xs) * length(ys) * length(zs)
    (length(bx) == npts && length(by) == npts && length(bz) == npts) ||
        throw(ArgumentError("B field component lengths must equal nx*ny*nz ($npts)."))
    any_e = !isempty(ex) || !isempty(ey) || !isempty(ez)
    if any_e && !(length(ex) == npts && length(ey) == npts && length(ez) == npts)
        throw(ArgumentError("E field component lengths must equal nx*ny*nz ($npts)."))
    end
    has_e = any_e
    dir = dirname(abspath(path))
    isdir(dir) || mkpath(dir)
    open(path, "w") do io
        write(io, UInt8('T'), UInt8('P'), UInt8('F'), UInt8('D'))
        write(io, htol(UInt32(1)))
        write(io, htol(has_e ? UInt32(1) : UInt32(0)))
        write(io, htol(Int32(length(xs))))
        write(io, htol(Int32(length(ys))))
        write(io, htol(Int32(length(zs))))
        for v in xs
            write(io, htol(v))
        end
        for v in ys
            write(io, htol(v))
        end
        for v in zs
            write(io, htol(v))
        end
        @inbounds for i in eachindex(bx)
            write(io, htol(bx[i]))
            write(io, htol(by[i]))
            write(io, htol(bz[i]))
        end
        if has_e
            @inbounds for i in eachindex(ex)
                write(io, htol(ex[i]))
                write(io, htol(ey[i]))
                write(io, htol(ez[i]))
            end
        end
    end
    return path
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
    return write_tpfield(path, xs, ys, zs, bx, by, bz)
end

function load_field_file(path::String; order::Int = 1)::FieldModel
    clean_path = String(strip(path))
    isempty(clean_path) && return _error_field_bundle(
        Int32(FIELD_FILE), "Enter a .tpfield, .vtk, or .field path.",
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
    elseif endswith(lower, ".tpfield")
        bytes = read(clean_path)
        return _load_tpfield_bytes(bytes, fname, order)
    elseif endswith(lower, ".vtk")
        bytes = read(clean_path)
        return _load_vtk_bytes(bytes, fname, order)
    end
    return _error_field_bundle(
        Int32(FIELD_FILE), "Unsupported extension (expected .tpfield, .vtk, or .field).",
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
