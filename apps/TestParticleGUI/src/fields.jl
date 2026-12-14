@enum FieldSourceKind::Int32 begin
    FIELD_PRESET = Int32(1)
    FIELD_ANALYTICAL = Int32(2)
    FIELD_FILE = Int32(3)
end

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
    B(r) = SA[0.0, 0.0, 1.0e-8]
    E(r) = SA[5.0e-10, 0.0, 0.0]
    """,
    """
    # Grad-B magnetic field along +y (SI)
    function B(r)
        bz = 1.0e-8 * (1.0 + 0.15 * r[2])
        return SA[0.0, 0.0, bz]
    end
    E(r) = SA[0.0, 0.0, 0.0]
    """,
    """
    # Time-dependent wave field (r, t) -> SA[...]
    function B(r, t)
        bz = 1.0e-8 * (1.0 + 0.25 * sin(0.5 * t))
        return SA[0.0, 0.0, bz]
    end
    E(r, t) = SA[2.0e-9 * cos(0.5 * t), 0.0, 0.0]
    """,
    """
    # Axisymmetric magnetic bottle (SI)
    function B(r)
        x, y, z = r[1], r[2], r[3]
        L = 2.0
        b0 = 1.0e-8
        bz = b0 * (1.0 + (z / L)^2)
        bx = -b0 * x * z / (L^2)
        by = -b0 * y * z / (L^2)
        return SA[bx, by, bz]
    end
    E(r) = SA[0.0, 0.0, 0.0]
    """,
]

mutable struct ActiveFieldBundle
    source::Int32
    E_field::TestParticle.AbstractField
    B_field::TestParticle.AbstractField
    e_const::SVector{3, Float64}
    has_const_e::Bool
    summary::String
    error_msg::String
    has_grid_bounds::Bool
    grid_lo::SVector{3, Float64}
    grid_hi::SVector{3, Float64}
end

function preset_field_bundle(scenario::Int32, params::SimParams)::ActiveFieldBundle
    e_f, b_f, e0, has_e = _build_preset_eb(scenario, params)
    idx = clamp(Int(scenario), 1, length(SCENARIO_NAMES))
    return ActiveFieldBundle(
        Int32(FIELD_PRESET),
        TestParticle.prepare_field(e_f; erased = true),
        TestParticle.prepare_field(b_f; erased = true),
        e0,
        has_e,
        "Preset: " * SCENARIO_NAMES[idx],
        "",
        false,
        SA[-4.0, -4.0, -4.0],
        SA[4.0, 4.0, 4.0],
    )
end

function _error_field_bundle(source::Int32, msg::String)::ActiveFieldBundle
    return ActiveFieldBundle(
        source,
        TestParticle.ZeroField(),
        TestParticle.ZeroField(),
        SA[0.0, 0.0, 0.0],
        false,
        "Field error",
        msg,
        false,
        SA[-4.0, -4.0, -4.0],
        SA[4.0, 4.0, 4.0],
    )
end

function _probe_field(fn, name::String)
    itd = Base.invokelatest(TestParticle.is_time_dependent, fn)
    r_test = SA[1.0, 0.0, 0.0]
    val = itd ? Base.invokelatest(fn, r_test, 0.0) : Base.invokelatest(fn, r_test)
    length(val) == 3 ||
        throw(ArgumentError("$name must return a 3-element vector."))
    sv = SVector{3, Float64}(val[1], val[2], val[3])
    all(isfinite, sv) ||
        throw(ArgumentError("$name returned NaN/Inf at probe point (1, 0, 0)."))
    return itd, sv
end

function _wrap_erased_in_latest(fn, itd::Bool)
    ef = Base.invokelatest(TestParticle.ErasedFunction, fn, itd)
    return TestParticle.Field{itd, TestParticle.ErasedFunction}(ef)
end

function compile_analytical_fields(code::String)::ActiveFieldBundle
    stripped = strip(code)
    isempty(stripped) &&
        return _error_field_bundle(Int32(FIELD_ANALYTICAL), "Code buffer is empty.")

    try
        mod = Module()
        prelude = :(
            begin
                using StaticArrays: SA, SVector
                using LinearAlgebra: norm, ⋅, ×
                const Rₑ = $(TestParticle.Rₑ)
                const c = $(TestParticle.c)
                const BMoment_Earth = $(TestParticle.BMoment_Earth)
            end
        )
        Core.eval(mod, prelude)
        parsed = Meta.parseall(code)
        Core.eval(mod, parsed)

        has_b = Base.invokelatest(isdefined, mod, :B)
        has_b || return _error_field_bundle(
            Int32(FIELD_ANALYTICAL),
            "Define function B(r) or B(r, t) returning a 3-vector.",
        )
        b_raw = Base.invokelatest(getfield, mod, :B)
        b_itd, _ = _probe_field(b_raw, "B")
        b_erased = _wrap_erased_in_latest(b_raw, b_itd)

        e_erased = if Base.invokelatest(isdefined, mod, :E)
            e_raw = Base.invokelatest(getfield, mod, :E)
            e_itd, _ = _probe_field(e_raw, "E")
            _wrap_erased_in_latest(e_raw, e_itd)
        else
            TestParticle.ZeroField()
        end

        kind_str = b_itd ? "time-dependent" : "static"
        return ActiveFieldBundle(
            Int32(FIELD_ANALYTICAL),
            e_erased,
            b_erased,
            SA[0.0, 0.0, 0.0],
            false,
            "Analytical (" * kind_str * ")",
            "",
            false,
            SA[-4.0, -4.0, -4.0],
            SA[4.0, 4.0, 4.0],
        )
    catch err
        return _error_field_bundle(
            Int32(FIELD_ANALYTICAL), sprint(showerror, err),
        )
    end
end

function _extract_jld2_grids(f)
    if haskey(f, "grid")
        raw_g = f["grid"]
        raw_g isa Tuple || raw_g isa AbstractVector ||
            throw(ArgumentError("\"grid\" must be a tuple or vector of axis vectors."))
        1 <= length(raw_g) <= 3 ||
            throw(ArgumentError("\"grid\" must contain 1, 2, or 3 axes."))
        return Tuple(collect(Float64, g) for g in raw_g)
    elseif haskey(f, "x")
        gx = collect(Float64, f["x"])
        if haskey(f, "y") && haskey(f, "z")
            return (gx, collect(Float64, f["y"]), collect(Float64, f["z"]))
        elseif haskey(f, "y")
            return (gx, collect(Float64, f["y"]))
        else
            return (gx,)
        end
    end
    throw(ArgumentError("JLD2 file requires \"grid\" or \"x\"[, \"y\", \"z\"] axes."))
end

function _extract_jld2_field_array(
        f,
        combined_key::String,
        comp_keys::NTuple{3, String},
        expected_dims::Tuple,
    )
    naxes = length(expected_dims)
    if haskey(f, combined_key)
        arr = f[combined_key]
        if eltype(arr) <: SVector{3}
            size(arr) == expected_dims || throw(
                ArgumentError(
                    "Field \"$combined_key\" size $(size(arr)) != $expected_dims.",
                ),
            )
            return SVector{3, Float64}[SVector{3, Float64}(v) for v in arr]
        elseif ndims(arr) == naxes + 1 && size(arr, 1) == 3 &&
                size(arr)[2:end] == expected_dims
            return Array{Float64}(arr)
        else
            throw(
                ArgumentError(
                    "Field \"$combined_key\" must have size (3, $(expected_dims...)).",
                ),
            )
        end
    elseif all(k -> haskey(f, k), comp_keys)
        ax = f[comp_keys[1]]
        ay = f[comp_keys[2]]
        az = f[comp_keys[3]]
        (
            size(ax) == expected_dims && size(ay) == expected_dims &&
                size(az) == expected_dims
        ) || throw(
            ArgumentError("Component arrays $comp_keys must match size $expected_dims."),
        )
        out = Array{Float64}(undef, 3, expected_dims...)
        @inbounds for idx in CartesianIndices(expected_dims)
            out[1, idx] = Float64(ax[idx])
            out[2, idx] = Float64(ay[idx])
            out[3, idx] = Float64(az[idx])
        end
        return out
    end
    return nothing
end

function _grid_extrema(grids::Tuple)
    lo = Float64[-4.0, -4.0, -4.0]
    hi = Float64[4.0, 4.0, 4.0]
    for (k, g) in enumerate(grids)
        k > 3 && break
        lo[k], hi[k] = extrema(g)
    end
    return SA[lo[1], lo[2], lo[3]], SA[hi[1], hi[2], hi[3]]
end

function load_field_file(path::String; order::Int = 1)::ActiveFieldBundle
    clean_path = strip(path)
    isempty(clean_path) &&
        return _error_field_bundle(Int32(FIELD_FILE), "Enter a .jld2 or .jl file path.")
    isfile(clean_path) ||
        return _error_field_bundle(Int32(FIELD_FILE), "File not found: " * clean_path)

    lower = lowercase(clean_path)
    fname = basename(clean_path)
    if endswith(lower, ".jl")
        code = read(clean_path, String)
        bundle = compile_analytical_fields(code)
        isempty(bundle.error_msg) || return _error_field_bundle(
            Int32(FIELD_FILE), bundle.error_msg,
        )
        return ActiveFieldBundle(
            Int32(FIELD_FILE),
            bundle.E_field,
            bundle.B_field,
            bundle.e_const,
            bundle.has_const_e,
            "File: " * fname,
            "",
            false,
            bundle.grid_lo,
            bundle.grid_hi,
        )
    elseif endswith(lower, ".jld2")
        try
            return JLD2.jldopen(clean_path, "r") do f
                grids = _extract_jld2_grids(f)
                dims = map(length, grids)
                b_arr = _extract_jld2_field_array(f, "B", ("Bx", "By", "Bz"), dims)
                b_arr === nothing && throw(
                    ArgumentError("JLD2 file requires \"B\" or (\"Bx\", \"By\", \"Bz\")."),
                )
                b_itp = TestParticle.build_interpolator(
                    b_arr, grids; order = order, bc = TestParticle.FillExtrap(NaN),
                )
                b_erased = TestParticle.ErasedField(b_itp)

                e_arr = _extract_jld2_field_array(f, "E", ("Ex", "Ey", "Ez"), dims)
                e_erased = if e_arr === nothing
                    TestParticle.ZeroField()
                else
                    e_itp = TestParticle.build_interpolator(
                        e_arr, grids; order = order, bc = TestParticle.FillExtrap(NaN),
                    )
                    TestParticle.ErasedField(e_itp)
                end

                glo, ghi = _grid_extrema(grids)
                dim_str = join(dims, "x")
                ord_str = order == 3 ? "cubic" : "linear"
                return ActiveFieldBundle(
                    Int32(FIELD_FILE),
                    e_erased,
                    b_erased,
                    SA[0.0, 0.0, 0.0],
                    false,
                    "Grid: $fname ($dim_str, $ord_str)",
                    "",
                    true,
                    glo,
                    ghi,
                )
            end
        catch err
            return _error_field_bundle(Int32(FIELD_FILE), sprint(showerror, err))
        end
    end

    return _error_field_bundle(
        Int32(FIELD_FILE), "Unsupported extension (expected .jld2 or .jl).",
    )
end

function write_sample_field_jld2(path::String)::String
    x = collect(range(-4.0, 4.0; length = 25))
    y = collect(range(-4.0, 4.0; length = 25))
    z = collect(range(-4.0, 4.0; length = 25))
    B = zeros(Float64, 3, length(x), length(y), length(z))
    E = zeros(Float64, 3, length(x), length(y), length(z))
    b0 = 1.0e-8
    L = 2.0
    @inbounds for k in eachindex(z), j in eachindex(y), i in eachindex(x)
        xi, yj, zk = x[i], y[j], z[k]
        B[1, i, j, k] = -b0 * xi * zk / (L^2)
        B[2, i, j, k] = -b0 * yj * zk / (L^2)
        B[3, i, j, k] = b0 * (1.0 + (zk / L)^2)
    end
    mkpath(dirname(abspath(path)))
    JLD2.jldsave(path; x, y, z, B, E)
    return path
end

function sample_field_slice!(
        mat::Matrix{Float64},
        B_field::TestParticle.AbstractField,
        E_field::TestParticle.AbstractField,
        bmin::SVector{3, Float64},
        bmax::SVector{3, Float64},
        unit_to_si::Float64,
        plane::Int32,
        slice_frac::Float64,
        qty::Int32,
        t::Float64,
        val_scale::Float64,
    )::Nothing
    nrows, ncols = size(mat)
    (nrows == 0 || ncols == 0) && return nothing

    s = clamp(slice_frac, 0.0, 1.0)
    x0, y0, z0 = bmin[1], bmin[2], bmin[3]
    x1 = max(bmax[1], x0 + 1.0e-6)
    y1 = max(bmax[2], y0 + 1.0e-6)
    z1 = max(bmax[3], z0 + 1.0e-6)

    @inbounds for row in 1:nrows
        fv = 1.0 - Float64(row - 1) / Float64(max(nrows - 1, 1))
        for col in 1:ncols
            fu = Float64(col - 1) / Float64(max(ncols - 1, 1))
            r_disp = if plane == Int32(1)
                SA[x0 + fu * (x1 - x0), y0 + fv * (y1 - y0), z0 + s * (z1 - z0)]
            elseif plane == Int32(2)
                SA[x0 + fu * (x1 - x0), y0 + s * (y1 - y0), z0 + fv * (z1 - z0)]
            else
                SA[x0 + s * (x1 - x0), y0 + fu * (y1 - y0), z0 + fv * (z1 - z0)]
            end
            r_si = r_disp * unit_to_si
            vec = if qty == Int32(2)
                _eval_vec3(E_field, r_si, t)
            else
                _eval_vec3(B_field, r_si, t)
            end
            mag = norm(vec) * val_scale
            mat[row, col] = isfinite(mag) ? mag : 0.0
        end
    end
    return nothing
end
