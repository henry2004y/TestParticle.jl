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
