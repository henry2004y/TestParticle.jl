const PLOT_MODE_NAMES = String["Energy(t)", "|B|(t)", "X-Z Phase", "Field Slice"]
const SIDEBAR_TABS = String["Setup", "EM Field", "Display"]
const INTERP_ORDER_NAMES = String["Linear", "Cubic"]
const SLICE_PLANE_NAMES = String["X-Y", "X-Z", "Y-Z"]
const SLICE_QTY_NAMES = String["|B|", "|E|"]
const HEADER_SCENARIO_CUSTOM = Int32(length(SCENARIO_NAMES) + 1)
const HEADER_SCENARIO_NAMES = String[SCENARIO_NAMES..., "Custom"]

mutable struct ControlSpinBoxes
    x0::SpinBoxState
    y0::SpinBoxState
    z0::SpinBoxState
    vx0::SpinBoxState
    vy0::SpinBoxState
    vz0::SpinBoxState
    ek_ev::SpinBoxState
    pitch_deg::SpinBoxState
    azim_deg::SpinBoxState
    q_c::SpinBoxState
    m_kg::SpinBoxState
    t_end::SpinBoxState
    steps_per_gyro::SpinBoxState
    bx_lo::SpinBoxState
    by_lo::SpinBoxState
    bz_lo::SpinBoxState
    bx_hi::SpinBoxState
    by_hi::SpinBoxState
    bz_hi::SpinBoxState
    r_min::SpinBoxState
    r_max::SpinBoxState
end

function ControlSpinBoxes(c::CustomConfig, bc::BoundaryConfig)
    return ControlSpinBoxes(
        SpinBoxState(c.x0; scientific = false),
        SpinBoxState(c.y0; scientific = false),
        SpinBoxState(c.z0; scientific = false),
        SpinBoxState(c.vx0; scientific = true),
        SpinBoxState(c.vy0; scientific = true),
        SpinBoxState(c.vz0; scientific = true),
        SpinBoxState(c.ek_ev; scientific = true),
        SpinBoxState(c.pitch_deg; scientific = false),
        SpinBoxState(c.azim_deg; scientific = false),
        SpinBoxState(c.q_c; scientific = true),
        SpinBoxState(c.m_kg; scientific = true),
        SpinBoxState(c.t_end; scientific = false),
        SpinBoxState(Float64(c.steps_per_gyro); scientific = false),
        SpinBoxState(bc.lo.x; scientific = false),
        SpinBoxState(bc.lo.y; scientific = false),
        SpinBoxState(bc.lo.z; scientific = false),
        SpinBoxState(bc.hi.x; scientific = false),
        SpinBoxState(bc.hi.y; scientific = false),
        SpinBoxState(bc.hi.z; scientific = false),
        SpinBoxState(bc.r_min; scientific = false),
        SpinBoxState(bc.r_max; scientific = false),
    )
end

mutable struct AppState
    params::SimParams
    custom::CustomConfig
    bc::BoundaryConfig
    spins::ControlSpinBoxes
    data::TrajectoryData
    cam::Camera3D
    setup_mode::Int32
    sidebar_tab::Int32
    field_source::Int32
    preset_field_idx::Int32
    field_bundle::ActiveFieldBundle
    code_buf::CodeBuffer
    file_path_buf::TextBuffer
    file_dialog::FileDialogState
    interp_order::Int32
    slice_hm::HeatmapState
    slice_data::Matrix{Float64}
    slice_tmp::Matrix{Float64}
    slice_plane::Int32
    slice_qty::Int32
    slice_frac::Float32
    slice_dirty::Bool
    slice_error_msg::String
    auto_run::Bool
    dirty::Bool
    custom_synced_preset::Bool
    custom_user_edited::Bool
    light_mode::Bool
    playing::Bool
    play_frac::Float32
    plot_mode::Int32
    plot_state::PlotState
    plot_config::PlotConfig
    series_views::Vector{PlotSeriesView}
    s1::Float32
    s2::Float32
    s3::Float32
    s4::Float32
    err_str::String
    tgyro_str::String
    time_cap_str::String
    fate_str::String
    status_msg::String
end

function _fmt_sci(v::Float64)::String
    v == 0.0 && return "0.00e0"
    !isfinite(v) && return string(v)
    exp10 = floor(Int, log10(abs(v)))
    mant = v / (10.0^exp10)
    mant_r = round(mant; digits = 2)
    if abs(mant_r) >= 10.0
        mant_r /= 10.0
        exp10 += 1
    end
    return string(mant_r) * "e" * string(exp10)
end

function _fate_label(fate::ExitFate)::String
    fate == FATE_INNER_BOUNDARY && return "Fate: Absorbed (Inner)"
    fate == FATE_OUTER_BOUNDARY && return "Fate: Absorbed (Outer)"
    fate == FATE_OUTSIDE && return "Fate: Outside Domain"
    return "Fate: Active"
end

function _safe_isdir(dir::String)::Bool
    isempty(dir) && return false
    return try
        isdir(dir)
    catch
        false
    end
end

function _is_dir_writable(dir::String)::Bool
    _safe_isdir(dir) || return false
    probe = joinpath(dir, ".testparticle_gui_write_probe_" * string(getpid()))
    created = false
    try
        open(probe, "w") do _
        end
        created = true
    catch
        return false
    end
    if created
        try
            rm(probe; force = true)
        catch
        end
    end
    return true
end

function _default_user_dir(
        cwd::String = pwd(),
        home::String = get(ENV, "HOME", get(ENV, "USERPROFILE", ""));
        require_writable::Bool = true,
    )::String
    if !isempty(cwd) && cwd != "/" && _safe_isdir(cwd) &&
            (!require_writable || _is_dir_writable(cwd))
        return cwd
    end
    if !isempty(home) && _safe_isdir(home) &&
            (!require_writable || _is_dir_writable(home))
        return home
    end
    return _safe_isdir(home) ? home : cwd
end

function _sync_sliders_from_params!(app::AppState)::Nothing
    app.s1 = Float32(app.params.p1)
    app.s2 = Float32(app.params.p2)
    app.s3 = Float32(app.params.p3)
    app.s4 = Float32(app.params.p4)
    return nothing
end

function _safe_domain(xs::Vector{Float64}, ys::Vector{Float64})::PlotDomain
    if isempty(xs) || isempty(ys)
        return PlotDomain(0.0, 1.0, 0.0, 1.0)
    end
    xmin, xmax = extrema(xs)
    ymin, ymax = extrema(ys)
    if !(isfinite(xmin) && isfinite(xmax) && isfinite(ymin) && isfinite(ymax))
        return PlotDomain(0.0, 1.0, 0.0, 1.0)
    end
    dx = xmax - xmin
    dy = ymax - ymin
    px = dx > 1.0e-12 ? 0.03 * dx : max(0.1 * abs(xmin), 0.5)
    min_py = max(0.02 * max(abs(ymin), abs(ymax)), 1.0e-6)
    py = max(0.08 * dy, min_py)
    return PlotDomain(xmin - px, xmax + px, ymin - py, ymax + py)
end

function update_plot_views!(app::AppState)::Nothing
    d = app.data
    empty!(app.series_views)
    col1 = app.light_mode ? rgba(2, 132, 199) : rgba(56, 189, 248)
    col2 = app.light_mode ? rgba(217, 119, 6) : rgba(251, 146, 60)

    if app.plot_mode == Int32(1)
        push!(
            app.series_views,
            PlotSeriesView(
                d.ts, d.energy, col1;
                label = "KE [" * d.energy_unit * "]", stroke_w = 2.0f0,
            ),
        )
        dom = _safe_domain(d.ts, d.energy)
        app.plot_config = PlotConfig(;
            title = "Kinetic Energy vs Time",
            x_label = "t [s]",
            y_label = "KE [" * d.energy_unit * "]",
            kind = PLOT_LINE,
            show_legend = true,
            default_domain = dom,
        )
        app.plot_state = PlotState(dom)
    elseif app.plot_mode == Int32(2)
        push!(
            app.series_views,
            PlotSeriesView(
                d.ts, d.bmag, col2;
                label = "|B| [" * d.b_unit * "]", stroke_w = 2.0f0,
            ),
        )
        dom = _safe_domain(d.ts, d.bmag)
        app.plot_config = PlotConfig(;
            title = "Magnetic Field Magnitude along Orbit",
            x_label = "t [s]",
            y_label = "|B| [" * d.b_unit * "]",
            kind = PLOT_LINE,
            show_legend = true,
            default_domain = dom,
        )
        app.plot_state = PlotState(dom)
    else
        push!(
            app.series_views,
            PlotSeriesView(
                d.xs, d.zs, col1;
                label = "Full Orbit", stroke_w = 1.6f0,
            ),
        )
        if d.has_gc && app.params.show_gc && !isempty(d.gc_xs)
            gc_col = app.light_mode ? rgba(225, 29, 72) : rgba(244, 63, 94)
            push!(
                app.series_views,
                PlotSeriesView(
                    d.gc_xs, d.gc_zs, gc_col;
                    label = "Guiding Center", stroke_w = 2.2f0,
                ),
            )
        end
        dom = _safe_domain(d.xs, d.zs)
        app.plot_config = PlotConfig(;
            title = "X-Z Trajectory Projection",
            x_label = "x [" * d.length_unit * "]",
            y_label = "z [" * d.length_unit * "]",
            kind = PLOT_LINE,
            show_legend = true,
            default_domain = dom,
        )
        app.plot_state = PlotState(dom)
    end
    return nothing
end

function refresh_simulation!(app::AppState)::Nothing
    if app.setup_mode == Int32(SETUP_CUSTOM)
        if app.field_source == Int32(FIELD_PRESET)
            app.field_bundle = preset_field_bundle(app.preset_field_idx, app.params)
        end
        if !isempty(app.field_bundle.error_msg)
            app.data.error_msg = app.field_bundle.error_msg
            app.dirty = false
            return nothing
        end
        run_custom_simulation!(
            app.data,
            app.params,
            app.custom,
            app.bc,
            app.field_bundle,
        )
    else
        run_simulation!(app.data, app.params, app.bc)
    end

    app.err_str = app.data.has_energy_err ?
        ("|dE/E0|: " * _fmt_sci(app.data.rel_energy_err)) :
        "|dE/E0|: N/A"
    app.tgyro_str = "T_gyro: " * _fmt_sci(app.data.t_gyro) * " s"
    app.fate_str = _fate_label(app.data.exit_fate)
    app.time_cap_str = if app.data.time_capped
        "t capped: " * _fmt_sci(app.data.t_simulated) * " / " *
            string(round(app.data.t_requested; digits = 2)) * " s"
    else
        ""
    end
    update_plot_views!(app)
    app.slice_dirty = true
    app.dirty = false
    return nothing
end

function _refresh_slice!(app::AppState)::Nothing
    d = app.data
    fm = app.setup_mode == Int32(SETUP_CUSTOM) ?
        app.field_bundle : preset_field_bundle(app.params.scenario, app.params)
    val_scale = app.slice_qty == Int32(1) ? 1.0e9 : 1.0
    ok = sample_field_slice!(
        app.slice_tmp,
        fm,
        d.bounds_min,
        d.bounds_max,
        inv(max(d.length_scale, 1.0e-30)),
        app.slice_plane,
        Float64(app.slice_frac),
        app.slice_qty,
        0.0,
        val_scale,
    )
    if ok
        copyto!(app.slice_data, app.slice_tmp)
        update_heatmap!(app.slice_hm, app.slice_data)
        app.slice_error_msg = ""
    else
        app.slice_error_msg =
            "Field slice error: domain error (e.g. sqrt/log of non-positive input)."
    end
    app.slice_dirty = false
    return nothing
end

function AppState(;
        scenario::Int32 = Int32(SCENARIO_DIPOLE),
        light_mode::Bool = false,
        setup_mode::Int32 = Int32(SETUP_PRESET),
        sidebar_tab::Int32 = Int32(1),
        bc_kind::Int32 = Int32(BC_OPEN),
        field_source::Int32 = Int32(FIELD_PRESET),
        plot_mode::Int32 = Int32(1),
        file_path::String = "",
    )
    eff_setup = field_source != Int32(FIELD_PRESET) ? Int32(SETUP_CUSTOM) : setup_mode
    params = SimParams(; scenario = scenario)
    custom = CustomConfig()
    bc = BoundaryConfig()
    bc.kind = bc_kind
    spins = ControlSpinBoxes(custom, bc)
    data = TrajectoryData()
    cam = Camera3D()
    reset_camera!(cam, eff_setup == Int32(SETUP_CUSTOM) ? Int32(0) : scenario)
    code_buf = CodeBuffer(ANALYTICAL_TEMPLATES[2]; capacity = 16384)
    file_path_buf = TextBuffer(file_path; capacity = 1024)
    file_dialog = FileDialogState()
    slice_hm = HeatmapState(48, 48; cmap = CMAP_VIRIDIS)
    slice_data = zeros(Float64, 48, 48)
    slice_tmp = zeros(Float64, 48, 48)
    bundle = if field_source == Int32(FIELD_ANALYTICAL)
        compile_analytical_fields(code_buffer_string(code_buf))
    elseif field_source == Int32(FIELD_FILE) && !isempty(file_path)
        load_field_file(file_path; order = 1)
    else
        preset_field_bundle(scenario, params)
    end
    if bundle.has_grid_bounds
        _center_custom_if_outside!(custom, bundle.grid_lo, bundle.grid_hi)
    end
    dom = PlotDomain(0.0, 1.0, 0.0, 1.0)
    pcfg = PlotConfig(; default_domain = dom)
    app = AppState(
        params,
        custom,
        bc,
        spins,
        data,
        cam,
        eff_setup,
        sidebar_tab,
        field_source,
        scenario,
        bundle,
        code_buf,
        file_path_buf,
        file_dialog,
        Int32(1),
        slice_hm,
        slice_data,
        slice_tmp,
        Int32(1),
        Int32(1),
        0.5f0,
        true,
        "",
        true,
        true,
        false,
        false,
        light_mode,
        false,
        1.0f0,
        plot_mode,
        PlotState(dom),
        pcfg,
        PlotSeriesView[],
        Float32(params.p1),
        Float32(params.p2),
        Float32(params.p3),
        Float32(params.p4),
        "|dE/E0|: 0.00e0",
        "T_gyro: 0.00e0 s",
        "",
        "Fate: Active",
        "Ready",
    )
    refresh_simulation!(app)
    return app
end

function _spin_row!(
        ui::UIContext,
        id_name::String,
        label::String,
        st::SpinBoxState,
        val::Float64,
        min_v::Float64,
        max_v::Float64;
        step::Float64 = 1.0,
        scientific::Bool = false,
    )::Tuple{Float64, Bool}
    begin_hstack!(ui; gap = 6.0f0, weight = 0.0f0)
    ui_label!(ui, label; size_px = 12.0f0, color = ui.theme.text_muted)
    ui_spacer!(ui; weight = 1.0f0)
    new_v, committed = ui_spinbox!(
        ui, widget_id(id_name), st, val, min_v, max_v;
        step = step, scientific = scientific, width = 160.0f0, height = 26.0f0,
    )
    end_container!(ui)
    return new_v, committed
end

function _render_preset_controls!(ui::UIContext, app::AppState)::Nothing
    th = ui.theme
    ui_label!(ui, "Boris Solver"; size_px = 12.0f0, color = th.text_muted)
    new_solver = ui_segmented!(
        ui, widget_id("tp_solver"), SOLVER_NAMES, app.params.solver;
        height = 28.0f0,
    )
    if new_solver != app.params.solver
        app.params.solver = new_solver
        app.dirty = true
    end

    ui_label!(ui, "Particle Species"; size_px = 12.0f0, color = th.text_muted)
    new_species = ui_segmented!(
        ui, widget_id("tp_species"), SPECIES_NAMES, app.params.species;
        height = 28.0f0,
    )
    if new_species != app.params.species
        app.params.species = new_species
        app.dirty = true
    end

    specs = slider_specs(app.params.scenario)
    ns1 = ui_slider!(
        ui, widget_id("tp_s1"), specs[1].label, app.s1, specs[1].min_val, specs[1].max_val;
        width = 230.0f0, height = 34.0f0, is_int = specs[1].is_int,
    )
    if abs(ns1 - app.s1) > 1.0f-4
        app.s1 = ns1
        app.params.p1 = Float64(ns1)
        app.dirty = true
    end

    ns2 = ui_slider!(
        ui, widget_id("tp_s2"), specs[2].label, app.s2, specs[2].min_val, specs[2].max_val;
        width = 230.0f0, height = 34.0f0, is_int = specs[2].is_int,
    )
    if abs(ns2 - app.s2) > 1.0f-4
        app.s2 = ns2
        app.params.p2 = Float64(ns2)
        app.dirty = true
    end

    ns3 = ui_slider!(
        ui, widget_id("tp_s3"), specs[3].label, app.s3, specs[3].min_val, specs[3].max_val;
        width = 230.0f0, height = 34.0f0, is_int = specs[3].is_int,
    )
    if abs(ns3 - app.s3) > 1.0f-4
        app.s3 = ns3
        app.params.p3 = Float64(ns3)
        app.dirty = true
    end

    ns4 = ui_slider!(
        ui, widget_id("tp_s4"), specs[4].label, app.s4, specs[4].min_val, specs[4].max_val;
        width = 230.0f0, height = 34.0f0, is_int = specs[4].is_int,
    )
    if abs(ns4 - app.s4) > 1.0f-4
        app.s4 = ns4
        app.params.p4 = Float64(ns4)
        app.dirty = true
    end
    return nothing
end

function _mark_custom_edited!(app::AppState)::Nothing
    app.custom_user_edited = true
    app.custom_synced_preset = false
    app.auto_run && (app.dirty = true)
    return nothing
end

function _center_custom_if_outside!(
        c::CustomConfig, lo::Vec3, hi::Vec3,
    )::Nothing
    outside = c.x0 < lo.x || c.x0 > hi.x ||
        c.y0 < lo.y || c.y0 > hi.y ||
        c.z0 < lo.z || c.z0 > hi.z
    if outside
        mid = 0.5 * (lo + hi)
        c.x0 = mid.x
        c.y0 = mid.y
        c.z0 = mid.z
    end
    return nothing
end

function _render_custom_controls!(ui::UIContext, app::AppState)::Nothing
    th = ui.theme
    c = app.custom
    sp = app.spins

    ui_label!(ui, "Orbit Model"; size_px = 12.0f0, color = th.text_muted)
    m_idx = c.relativistic ? Int32(2) : Int32(1)
    new_m = ui_segmented!(ui, widget_id("tp_c_model"), MODEL_NAMES, m_idx; height = 26.0f0)
    if new_m != m_idx
        c.relativistic = (new_m == Int32(2))
        _mark_custom_edited!(app)
    end

    ui_label!(ui, "Boris Solver"; size_px = 12.0f0, color = th.text_muted)
    new_solver = ui_segmented!(
        ui, widget_id("tp_c_solver"), SOLVER_NAMES, app.params.solver;
        height = 26.0f0,
    )
    if new_solver != app.params.solver
        app.params.solver = new_solver
        app.auto_run && (app.dirty = true)
    end

    ui_label!(ui, "Species"; size_px = 12.0f0, color = th.text_muted)
    new_sp = ui_dropdown!(
        ui, widget_id("tp_c_species"), c.species_idx, CUSTOM_SPECIES_NAMES;
        width = 230.0f0, height = 28.0f0,
    )
    if new_sp != c.species_idx
        c.species_idx = new_sp
        _mark_custom_edited!(app)
    end

    if c.species_idx == Int32(4)
        nv, ok = _spin_row!(
            ui, "tp_c_q", "q [C]", sp.q_c, c.q_c, -1.0e-15, 1.0e-15;
            step = 1.602e-19, scientific = true,
        )
        ok && (c.q_c = nv; _mark_custom_edited!(app))
        nv, ok = _spin_row!(
            ui, "tp_c_m", "m [kg]", sp.m_kg, c.m_kg, 1.0e-33, 1.0e-22;
            step = 1.0e-28, scientific = true,
        )
        ok && (c.m_kg = nv; _mark_custom_edited!(app))
    end

    ui_separator!(ui; label = "Initial State")
    nv, ok = _spin_row!(
        ui, "tp_c_x0", "x0 [m]", sp.x0, c.x0, -1.0e9, 1.0e9; step = 0.5,
    )
    ok && (c.x0 = nv; _mark_custom_edited!(app))
    nv, ok = _spin_row!(
        ui, "tp_c_y0", "y0 [m]", sp.y0, c.y0, -1.0e9, 1.0e9; step = 0.5,
    )
    ok && (c.y0 = nv; _mark_custom_edited!(app))
    nv, ok = _spin_row!(
        ui, "tp_c_z0", "z0 [m]", sp.z0, c.z0, -1.0e9, 1.0e9; step = 0.5,
    )
    ok && (c.z0 = nv; _mark_custom_edited!(app))

    new_ic = ui_segmented!(
        ui, widget_id("tp_c_icmode"), IC_MODE_NAMES, c.ic_mode; height = 26.0f0,
    )
    if new_ic != c.ic_mode
        c.ic_mode = new_ic
        _mark_custom_edited!(app)
    end

    if c.ic_mode == Int32(IC_CARTESIAN)
        nv, ok = _spin_row!(
            ui, "tp_c_vx0", "vx0 [m/s]", sp.vx0, c.vx0, -3.0e8, 3.0e8;
            step = 0.5, scientific = true,
        )
        ok && (c.vx0 = nv; _mark_custom_edited!(app))
        nv, ok = _spin_row!(
            ui, "tp_c_vy0", "vy0 [m/s]", sp.vy0, c.vy0, -3.0e8, 3.0e8;
            step = 0.5, scientific = true,
        )
        ok && (c.vy0 = nv; _mark_custom_edited!(app))
        nv, ok = _spin_row!(
            ui, "tp_c_vz0", "vz0 [m/s]", sp.vz0, c.vz0, -3.0e8, 3.0e8;
            step = 0.5, scientific = true,
        )
        ok && (c.vz0 = nv; _mark_custom_edited!(app))
    else
        nv, ok = _spin_row!(
            ui, "tp_c_ek", "Ek [eV]", sp.ek_ev, c.ek_ev, 1.0e-9, 1.0e9;
            step = 100.0, scientific = true,
        )
        ok && (c.ek_ev = nv; _mark_custom_edited!(app))
        nv, ok = _spin_row!(
            ui, "tp_c_pitch", "Pitch [deg]", sp.pitch_deg, c.pitch_deg, 0.0, 180.0;
            step = 5.0,
        )
        ok && (c.pitch_deg = nv; _mark_custom_edited!(app))
        nv, ok = _spin_row!(
            ui, "tp_c_azim", "Phase [deg]", sp.azim_deg, c.azim_deg, 0.0, 360.0;
            step = 15.0,
        )
        ok && (c.azim_deg = nv; _mark_custom_edited!(app))
    end

    nv, ok = _spin_row!(
        ui, "tp_c_tend", "Time [s]", sp.t_end, c.t_end, 1.0e-6, 1.0e4; step = 5.0,
    )
    ok && (c.t_end = nv; _mark_custom_edited!(app))
    nv, ok = _spin_row!(
        ui, "tp_c_spg", "Steps/gyro", sp.steps_per_gyro, Float64(c.steps_per_gyro),
        8.0, 200.0; step = 5.0,
    )
    ok && (c.steps_per_gyro = Int32(round(Int, nv)); _mark_custom_edited!(app))

    begin_hstack!(ui; gap = 6.0f0, weight = 0.0f0)
    app.auto_run = ui_toggle!(
        ui, widget_id("tp_c_autorun"), "Auto", app.auto_run; height = 26.0f0,
    )
    run_clicked = ui_button!(
        ui, widget_id("tp_c_run"), "Run";
        min_w = 100.0f0, height = 28.0f0, weight = 1.0f0,
    )
    run_clicked && (app.dirty = true)
    end_container!(ui)
    return nothing
end

function _render_boundary_controls!(ui::UIContext, app::AppState)::Nothing
    bc = app.bc
    sp = app.spins
    u_lbl = app.setup_mode == Int32(SETUP_CUSTOM) ? "m" : app.data.length_unit

    ui_separator!(ui; label = "Boundary (" * u_lbl * ")")
    new_kind = ui_dropdown!(
        ui, widget_id("tp_bc_kind"), bc.kind, BOUNDARY_NAMES;
        width = 230.0f0, height = 28.0f0,
    )
    if new_kind != bc.kind
        bc.kind = new_kind
        app.dirty = true
    end

    if bc.kind in (
            Int32(BC_ABSORBING_BOX),
            Int32(BC_REFLECTING_BOX),
            Int32(BC_PERIODIC_BOX),
        )
        lx, ok1 = _spin_row!(
            ui, "tp_bx_lo", "x min", sp.bx_lo, bc.lo.x, -1.0e9, 1.0e9; step = 0.5,
        )
        hx, ok2 = _spin_row!(
            ui, "tp_bx_hi", "x max", sp.bx_hi, bc.hi.x, -1.0e9, 1.0e9; step = 0.5,
        )
        ly, ok3 = _spin_row!(
            ui, "tp_by_lo", "y min", sp.by_lo, bc.lo.y, -1.0e9, 1.0e9; step = 0.5,
        )
        hy, ok4 = _spin_row!(
            ui, "tp_by_hi", "y max", sp.by_hi, bc.hi.y, -1.0e9, 1.0e9; step = 0.5,
        )
        lz, ok5 = _spin_row!(
            ui, "tp_bz_lo", "z min", sp.bz_lo, bc.lo.z, -1.0e9, 1.0e9; step = 0.5,
        )
        hz, ok6 = _spin_row!(
            ui, "tp_bz_hi", "z max", sp.bz_hi, bc.hi.z, -1.0e9, 1.0e9; step = 0.5,
        )
        if ok1 || ok2 || ok3 || ok4 || ok5 || ok6
            bc.lo = Vec3(lx, ly, lz)
            bc.hi = Vec3(hx, hy, hz)
            app.dirty = true
        end
    elseif bc.kind == Int32(BC_ABSORBING_SPHERE)
        rm, ok = _spin_row!(
            ui, "tp_b_rmax", "R max", sp.r_max, bc.r_max, 1.0e-6, 1.0e9; step = 0.5,
        )
        ok && (bc.r_max = rm; app.dirty = true)
    elseif bc.kind == Int32(BC_ABSORBING_SHELL)
        r1, ok1 = _spin_row!(
            ui, "tp_b_rmin", "R min", sp.r_min, bc.r_min, 0.0, 1.0e9; step = 0.25,
        )
        r2, ok2 = _spin_row!(
            ui, "tp_b_rmax2", "R max", sp.r_max, bc.r_max, 1.0e-6, 1.0e9; step = 0.5,
        )
        if ok1 || ok2
            bc.r_min = r1
            bc.r_max = r2
            app.dirty = true
        end
    end

    if bc.kind != Int32(BC_OPEN)
        new_wf = ui_toggle!(
            ui, widget_id("tp_bc_wf"), "Show Boundary", bc.show_wireframe; height = 24.0f0,
        )
        if new_wf != bc.show_wireframe
            bc.show_wireframe = new_wf
            app.dirty = true
        end
    end
    return nothing
end

function _prepare_custom_for_external_field!(
        app::AppState, bundle::ActiveFieldBundle,
    )::Nothing
    if app.custom_synced_preset
        reset_custom_defaults!(app.custom)
        app.custom_synced_preset = false
    end
    if bundle.has_grid_bounds && !app.custom_user_edited
        _center_custom_if_outside!(app.custom, bundle.grid_lo, bundle.grid_hi)
    end
    return nothing
end

function _rescale_active_bc!(
        app::AppState, old_unit::Float64, new_unit::Float64,
    )::Nothing
    if old_unit != new_unit && new_unit > 0.0
        _rescale_boundary!(app.bc, old_unit / new_unit)
    end
    return nothing
end

function _activate_custom_field!(app::AppState, bundle::ActiveFieldBundle)::Nothing
    was_preset = app.setup_mode == Int32(SETUP_PRESET)
    if was_preset
        _rescale_active_bc!(app, _preset_unit_to_si(app.params.scenario), 1.0)
    end
    app.setup_mode = Int32(SETUP_CUSTOM)
    _prepare_custom_for_external_field!(app, bundle)
    was_preset && reset_camera!(app.cam, Int32(0))
    app.play_frac = 1.0f0
    app.playing = false
    app.dirty = true
    return nothing
end

function _apply_analytical_code!(app::AppState)::Nothing
    bundle = compile_analytical_fields(code_buffer_string(app.code_buf))
    app.field_bundle = bundle
    app.field_source = Int32(FIELD_ANALYTICAL)
    if isempty(bundle.error_msg)
        _activate_custom_field!(app, bundle)
    else
        app.setup_mode = Int32(SETUP_CUSTOM)
        app.data.error_msg = bundle.error_msg
    end
    return nothing
end

function _apply_loaded_file!(app::AppState, path::String)::Nothing
    ord = app.interp_order == Int32(2) ? 3 : 1
    bundle = load_field_file(path; order = ord)
    app.field_bundle = bundle
    app.field_source = Int32(FIELD_FILE)
    if isempty(bundle.error_msg)
        _activate_custom_field!(app, bundle)
    else
        app.setup_mode = Int32(SETUP_CUSTOM)
        app.data.error_msg = bundle.error_msg
    end
    return nothing
end

function _render_em_field_tab!(ui::UIContext, app::AppState)::Nothing
    th = ui.theme
    new_src = ui_segmented!(
        ui, widget_id("tp_fsrc"), FIELD_SOURCE_NAMES, app.field_source; height = 28.0f0,
    )
    if new_src != app.field_source
        app.field_source = new_src
        if new_src == Int32(FIELD_PRESET)
            app.field_bundle = preset_field_bundle(app.preset_field_idx, app.params)
            app.setup_mode == Int32(SETUP_CUSTOM) && (app.dirty = true)
        elseif new_src == Int32(FIELD_ANALYTICAL)
            _apply_analytical_code!(app)
        else
            fpath = strip(text_buffer_string(app.file_path_buf))
            if isfile(fpath)
                _apply_loaded_file!(app, String(fpath))
            end
        end
    end

    if app.field_source == Int32(FIELD_PRESET)
        ui_label!(ui, "Custom-Mode Preset Field"; size_px = 12.0f0, color = th.text_muted)
        new_pf = ui_dropdown!(
            ui, widget_id("tp_preset_f"), app.preset_field_idx, SCENARIO_NAMES;
            width = 230.0f0, height = 28.0f0,
        )
        if new_pf != app.preset_field_idx
            app.preset_field_idx = new_pf
            app.field_bundle = preset_field_bundle(new_pf, app.params)
            app.setup_mode == Int32(SETUP_CUSTOM) && (app.dirty = true)
        end
        ui_label!(
            ui, "Uses built-in scenario EM fields in Custom Setup.";
            size_px = 11.0f0, color = th.text_muted,
        )
    elseif app.field_source == Int32(FIELD_ANALYTICAL)
        ui_label!(ui, "Templates"; size_px = 12.0f0, color = th.text_muted)
        begin_hstack!(ui; gap = 6.0f0, weight = 0.0f0)
        for k in 1:2
            if ui_button!(
                    ui, widget_id("tp_tpl_" * string(k)), ANALYTICAL_TEMPLATE_NAMES[k];
                    min_w = 90.0f0, height = 24.0f0, weight = 1.0f0,
                )
                code_buffer_set!(app.code_buf, ANALYTICAL_TEMPLATES[k])
            end
        end
        end_container!(ui)
        begin_hstack!(ui; gap = 6.0f0, weight = 0.0f0)
        for k in 3:4
            if ui_button!(
                    ui, widget_id("tp_tpl_" * string(k)), ANALYTICAL_TEMPLATE_NAMES[k];
                    min_w = 90.0f0, height = 24.0f0, weight = 1.0f0,
                )
                code_buffer_set!(app.code_buf, ANALYTICAL_TEMPLATES[k])
            end
        end
        end_container!(ui)

        ui_label!(
            ui, "Assign Bx/By/Bz & optional Ex/Ey/Ez (x, y, z, t)";
            size_px = 11.0f0, color = th.text_muted,
        )
        ui_code_editor!(
            ui, widget_id("tp_code_ed"), app.code_buf;
            syntax = SYNTAX_JULIA, show_line_numbers = true, font_size = 12.0f0,
            width = 240.0f0, height = 220.0f0,
        )
        if ui_button!(
                ui, widget_id("tp_compile_run"), "Compile & Run";
                min_w = 140.0f0, height = 28.0f0,
            )
            _apply_analytical_code!(app)
        end
        if isempty(app.field_bundle.error_msg)
            ui_label!(
                ui, app.field_bundle.summary;
                size_px = 12.0f0, mono = true, color = th.success,
            )
        else
            ui_label!(
                ui, app.field_bundle.error_msg;
                size_px = 11.0f0, mono = true, color = th.danger,
            )
        end
    else
        ui_label!(
            ui, "Load .vtk, .vti, .vtr, or .field";
            size_px = 12.0f0, color = th.text_muted,
        )
        ui_text_input!(
            ui, widget_id("tp_fpath"), app.file_path_buf;
            placeholder = "Path to .vtk, .vti, .vtr, or .field...",
            width = 230.0f0, height = 28.0f0,
        )
        begin_hstack!(ui; gap = 6.0f0, weight = 0.0f0)
        if ui_button!(
                ui, widget_id("tp_browse"), "Browse...";
                min_w = 90.0f0, height = 26.0f0, weight = 1.0f0,
            )
            open_file_dialog!(
                app.file_dialog;
                mode = FILE_DIALOG_OPEN,
                title = "Load EM Field (.vtk, .vti, .vtr, .field)",
                start_dir = _default_user_dir(),
            )
        end
        if ui_button!(
                ui, widget_id("tp_load_run"), "Load & Run";
                min_w = 100.0f0, height = 26.0f0, weight = 1.0f0,
            )
            _apply_loaded_file!(app, text_buffer_string(app.file_path_buf))
        end
        end_container!(ui)

        ui_label!(ui, "Grid Interpolation"; size_px = 11.0f0, color = th.text_muted)
        new_ord = ui_segmented!(
            ui, widget_id("tp_interp"), INTERP_ORDER_NAMES, app.interp_order;
            height = 24.0f0,
        )
        if new_ord != app.interp_order
            app.interp_order = new_ord
            if app.field_bundle.has_grid_bounds
                _apply_loaded_file!(app, text_buffer_string(app.file_path_buf))
            end
        end

        if app.field_bundle.has_grid_bounds
            if ui_button!(
                    ui, widget_id("tp_use_bounds"), "Use Grid Bounds";
                    min_w = 140.0f0, height = 26.0f0,
                )
                app.bc.kind = Int32(BC_ABSORBING_BOX)
                app.bc.lo = app.field_bundle.grid_lo
                app.bc.hi = app.field_bundle.grid_hi
                app.dirty = true
            end
        end

        if isempty(app.field_bundle.error_msg)
            ui_label!(
                ui, app.field_bundle.summary;
                size_px = 12.0f0, mono = true, color = th.success,
            )
        else
            ui_label!(
                ui, app.field_bundle.error_msg;
                size_px = 11.0f0, mono = true, color = th.danger,
            )
        end
        ui_label!(
            ui, "Formats: .vtk, .vti/.vtr (VTK XML), or .field";
            size_px = 10.0f0, color = th.text_muted,
        )
    end
    return nothing
end

function _render_display_tab!(
        ui::UIContext, app::AppState, metrics::AppMetrics,
    )::Nothing
    th = ui.theme
    app.params.show_full = ui_toggle!(
        ui, widget_id("tp_tog_full"), "Full Orbit", app.params.show_full; height = 24.0f0,
    )
    new_gc = ui_toggle!(
        ui, widget_id("tp_tog_gc"), "Guiding Center", app.params.show_gc; height = 24.0f0,
    )
    if new_gc != app.params.show_gc
        app.params.show_gc = new_gc
        app.dirty = true
    end
    app.params.show_guides = ui_toggle!(
        ui, widget_id("tp_tog_guides"), "Field Guides", app.params.show_guides;
        height = 24.0f0,
    )

    begin_hstack!(ui; gap = 6.0f0)
    play_lbl = app.playing ? "Pause" : "Play"
    play_clicked = ui_button!(
        ui, widget_id("tp_play"), play_lbl; min_w = 72.0f0, height = 28.0f0, weight = 1.0f0,
    )
    if play_clicked
        app.playing = !app.playing
        if app.playing && app.play_frac >= 0.99f0
            app.play_frac = 0.02f0
        end
    end
    full_clicked = ui_button!(
        ui, widget_id("tp_full_btn"), "Full";
        min_w = 60.0f0, height = 28.0f0, weight = 1.0f0,
    )
    if full_clicked
        app.playing = false
        app.play_frac = 1.0f0
    end
    end_container!(ui)

    new_frac = ui_slider!(
        ui, widget_id("tp_prog"), "Progress", app.play_frac, 0.02f0, 1.0f0;
        width = 230.0f0, height = 32.0f0,
    )
    if abs(new_frac - app.play_frac) > 1.0f-4
        app.play_frac = new_frac
    end

    ui_separator!(ui; label = "Diagnostics")
    ui_metric!(ui, "Solve (ms)", Float32(app.data.solve_ms); size_px = 13.0f0)
    ui_metric!(
        ui, "Samples", Float32(length(app.data.ts)); is_int = true, size_px = 13.0f0,
    )
    ui_metric!(ui, "FPS", metrics.fps; size_px = 13.0f0)
    ui_label!(ui, app.err_str; size_px = 12.0f0, mono = true, color = th.text_muted)
    ui_label!(ui, app.tgyro_str; size_px = 12.0f0, mono = true, color = th.text_muted)
    ui_label!(ui, app.fate_str; size_px = 12.0f0, mono = true, color = th.text_muted)
    if !isempty(app.time_cap_str)
        ui_label!(
            ui, app.time_cap_str; size_px = 12.0f0, mono = true, color = th.warning,
        )
    end
    if !isempty(app.data.error_msg)
        ui_label!(
            ui, app.data.error_msg; size_px = 12.0f0, mono = true, color = th.danger,
        )
    end
    return nothing
end

function render_app!(
        list::DrawList,
        app::AppState,
        ui::UIContext,
        w::Float32,
        h::Float32,
        metrics::AppMetrics,
    )::Nothing
    if app.dirty
        refresh_simulation!(app)
    end
    if app.plot_mode == Int32(4) && app.slice_dirty
        _refresh_slice!(app)
    end

    dt = metrics.fps > 1.0f0 ? clamp(1.0f0 / metrics.fps, 0.001f0, 0.05f0) : 0.016f0
    if app.playing
        app.play_frac += dt * 0.22f0
        if app.play_frac > 1.0f0
            app.play_frac = 0.02f0
        end
    end

    ui.theme = app.light_mode ? light_theme() : dark_theme()
    th = ui.theme

    viewport_id = widget_id("tp_viewport3d")
    plot_id = widget_id("tp_diag_plot")

    reset!(list)
    begin_frame!(ui, Rect(0.0f0, 0.0f0, w, h), dt)

    begin_vstack!(ui; gap = 8.0f0, padding = Edges(10.0f0), weight = 1.0f0)

    # Top header bar
    begin_hstack!(ui; gap = 10.0f0, padding = Edges(2.0f0, 6.0f0), weight = 0.0f0)
    ui_label!(ui, "TestParticle.jl"; size_px = 16.0f0, bold = true, color = th.accent)
    ui_label!(
        ui, "Interactive Charged Particle Explorer";
        size_px = 13.0f0, color = th.text_muted,
    )
    ui_spacer!(ui; weight = 1.0f0)
    ui_label!(ui, "Scenario:"; size_px = 13.0f0)
    cur_header_scen = app.setup_mode == Int32(SETUP_CUSTOM) ?
        HEADER_SCENARIO_CUSTOM : app.params.scenario
    new_scen = ui_dropdown!(
        ui, widget_id("tp_scenario"), cur_header_scen, HEADER_SCENARIO_NAMES;
        width = 225.0f0, height = 30.0f0,
    )
    if new_scen != cur_header_scen
        old_unit = app.setup_mode == Int32(SETUP_CUSTOM) ?
            1.0 : _preset_unit_to_si(app.params.scenario)
        if new_scen == HEADER_SCENARIO_CUSTOM
            _rescale_active_bc!(app, old_unit, 1.0)
            if app.field_source == Int32(FIELD_PRESET)
                sync_custom_from_preset!(app.custom, app.params)
                app.preset_field_idx = app.params.scenario
                app.custom_synced_preset = true
                app.custom_user_edited = false
            end
            app.setup_mode = Int32(SETUP_CUSTOM)
        else
            _rescale_active_bc!(app, old_unit, _preset_unit_to_si(new_scen))
            default_params!(app.params, new_scen)
            _sync_sliders_from_params!(app)
            reset_camera!(app.cam, new_scen)
            app.setup_mode = Int32(SETUP_PRESET)
            app.field_source = Int32(FIELD_PRESET)
            app.preset_field_idx = new_scen
            app.field_bundle = preset_field_bundle(new_scen, app.params)
        end
        app.play_frac = 1.0f0
        app.playing = false
        app.dirty = true
    end
    new_light = ui_toggle!(
        ui, widget_id("tp_theme"), "Light", app.light_mode; height = 28.0f0,
    )
    if new_light != app.light_mode
        app.light_mode = new_light
        update_plot_views!(app)
    end
    reset_btn = ui_button!(
        ui, widget_id("tp_reset_cam"), "Reset View"; min_w = 94.0f0, height = 30.0f0,
    )
    if reset_btn
        cam_scen = app.setup_mode == Int32(SETUP_CUSTOM) ? Int32(0) : app.params.scenario
        reset_camera!(app.cam, cam_scen)
    end
    end_container!(ui)

    # Main 2-pane split: sidebar (left) | 3D viewport + plot (right)
    begin_split!(
        ui, widget_id("tp_main_split");
        vertical = false, default_ratio = 0.28f0, min_px = 280.0f0, weight = 1.0f0,
    )

    begin_panel!(
        ui, "Controls"; padding = Edges(10.0f0), gap = 6.0f0, weight = 1.0f0,
    )
    app.sidebar_tab = ui_tab_bar!(
        ui, widget_id("tp_sidebar_tab"), app.sidebar_tab, SIDEBAR_TABS; height = 30.0f0,
    )
    begin_scroll!(ui, widget_id("tp_side_scroll"); gap = 6.0f0, weight = 1.0f0)
    if app.sidebar_tab == Int32(1)
        new_mode = ui_segmented!(
            ui, widget_id("tp_setup_mode"), SETUP_MODE_NAMES, app.setup_mode;
            height = 28.0f0,
        )
        if new_mode != app.setup_mode
            preset_unit = _preset_unit_to_si(app.params.scenario)
            if new_mode == Int32(SETUP_CUSTOM)
                _rescale_active_bc!(app, preset_unit, 1.0)
                if app.field_source == Int32(FIELD_PRESET)
                    sync_custom_from_preset!(app.custom, app.params)
                    app.preset_field_idx = app.params.scenario
                    app.custom_synced_preset = true
                    app.custom_user_edited = false
                end
            else
                _rescale_active_bc!(app, 1.0, preset_unit)
                app.field_source = Int32(FIELD_PRESET)
                app.field_bundle = preset_field_bundle(app.params.scenario, app.params)
            end
            app.setup_mode = new_mode
            app.dirty = true
        end
        if app.setup_mode == Int32(SETUP_PRESET)
            _render_preset_controls!(ui, app)
        else
            _render_custom_controls!(ui, app)
        end
        _render_boundary_controls!(ui, app)
    elseif app.sidebar_tab == Int32(2)
        _render_em_field_tab!(ui, app)
    else
        _render_display_tab!(ui, app, metrics)
    end
    end_scroll!(ui)

    # Compact always-visible status line at bottom of sidebar
    ui_separator!(ui)
    if !isempty(app.data.error_msg)
        ui_label!(
            ui, app.data.error_msg; size_px = 11.0f0, mono = true, color = th.danger,
        )
    end
    begin_hstack!(ui; gap = 8.0f0, weight = 0.0f0)
    ui_label!(ui, app.err_str; size_px = 11.0f0, mono = true, color = th.text_muted)
    ui_spacer!(ui; weight = 1.0f0)
    ui_label!(ui, app.fate_str; size_px = 11.0f0, mono = true, color = th.text_muted)
    end_container!(ui)
    end_container!(ui)

    split_second!(ui)

    begin_split!(
        ui, widget_id("tp_right_split");
        vertical = true, default_ratio = 0.65f0, min_px = 170.0f0, weight = 1.0f0,
    )

    ui_canvas!(ui, viewport_id; width = 480.0f0, height = 320.0f0, weight = 1.0f0)

    split_second!(ui)

    begin_panel!(
        ui, "Trajectory Telemetry"; padding = Edges(10.0f0), gap = 6.0f0, weight = 1.0f0,
    )
    begin_hstack!(ui; gap = 8.0f0, weight = 0.0f0)
    new_pmode = ui_segmented!(
        ui, widget_id("tp_plot_mode"), PLOT_MODE_NAMES, app.plot_mode;
        height = 26.0f0, weight = 1.0f0,
    )
    if new_pmode != app.plot_mode
        app.plot_mode = new_pmode
        if new_pmode == Int32(4)
            app.slice_dirty = true
        else
            update_plot_views!(app)
        end
    end
    if app.plot_mode != Int32(4)
        plot_reset_clicked = ui_button!(
            ui, widget_id("tp_plot_reset"), "Reset Zoom"; min_w = 90.0f0, height = 26.0f0,
        )
        if plot_reset_clicked
            reset_plot_zoom!(app.plot_state)
        end
    end
    end_container!(ui)

    if app.plot_mode == Int32(4)
        begin_hstack!(ui; gap = 8.0f0, weight = 0.0f0)
        new_pl = ui_segmented!(
            ui, widget_id("tp_sl_plane"), SLICE_PLANE_NAMES, app.slice_plane;
            height = 24.0f0, weight = 1.0f0,
        )
        if new_pl != app.slice_plane
            app.slice_plane = new_pl
            app.slice_dirty = true
        end
        new_qty = ui_segmented!(
            ui, widget_id("tp_sl_qty"), SLICE_QTY_NAMES, app.slice_qty;
            height = 24.0f0, weight = 0.6f0,
        )
        if new_qty != app.slice_qty
            app.slice_qty = new_qty
            app.slice_dirty = true
        end
        new_sfrac = ui_slider!(
            ui, widget_id("tp_sl_frac"), "Slice", app.slice_frac, 0.0f0, 1.0f0;
            width = 160.0f0, height = 26.0f0,
        )
        if abs(new_sfrac - app.slice_frac) > 1.0f-3
            app.slice_frac = new_sfrac
            app.slice_dirty = true
        end
        end_container!(ui)

        q_lbl = app.slice_qty == Int32(1) ? "|B| [nT]" : "|E| [V/m]"
        p_lbl = SLICE_PLANE_NAMES[clamp(Int(app.slice_plane), 1, 3)]
        if !isempty(app.slice_error_msg)
            ui_label!(
                ui, app.slice_error_msg; size_px = 11.0f0, mono = true, color = th.danger,
            )
        end
        ui_heatmap!(
            ui, widget_id("tp_slice_hm"), app.slice_hm, app.slice_data;
            title = q_lbl * " Slice (" * p_lbl * ")",
            show_colorbar = true, width = 480.0f0, height = 135.0f0, weight = 1.0f0,
        )
    else
        ui_plot!(
            ui, plot_id, app.plot_state, app.series_views, app.plot_config;
            width = 480.0f0, height = 150.0f0, weight = 1.0f0,
        )
    end
    end_container!(ui)

    end_split!(ui)
    end_split!(ui)
    end_container!(ui)

    accepted_file, _ = ui_file_dialog!(ui, widget_id("tp_file_dlg"), app.file_dialog)
    if accepted_file
        pstr = app.file_dialog.result_path
        app.file_path_buf = TextBuffer(pstr; capacity = 1024)
        _apply_loaded_file!(app, pstr)
    end

    if app.plot_mode != Int32(4) &&
            begin_context_menu!(ui, widget_id("tp_plot_ctx"), plot_id; width = 160.0f0)
        if ui_menu_item!(ui, widget_id("tp_ctx_reset"), "Reset Zoom")
            reset_plot_zoom!(app.plot_state)
        end
        if ui_menu_item!(ui, widget_id("tp_ctx_csv"), "Export CSV")
            csv_path = joinpath(_default_user_dir(), "testparticle_plot.csv")
            ok = export_plot_csv(csv_path, app.series_views)
            app.status_msg = ok ? ("Exported " * csv_path) : "CSV export failed"
        end
        end_context_menu!(ui)
    end

    end_base!(ui, list)
    vr, can_interact = begin_canvas!(ui, list, viewport_id)
    handle_viewport_input!(app.cam, ui, vr, can_interact)
    hud_lbl = if app.setup_mode == Int32(SETUP_CUSTOM)
        app.field_bundle.summary
    else
        ""
    end
    draw_viewport3d!(
        list, ui, vr, app.cam, app.data, app.params, app.play_frac, app.light_mode;
        hud_label = hud_lbl,
        is_custom = app.setup_mode == Int32(SETUP_CUSTOM),
    )
    end_canvas!(ui, list)
    end_overlays!(ui, list)
    return nothing
end

function _load_gui_atlas()::SDFFontAtlas
    fpath = default_system_font_path()
    mpath = default_system_mono_font_path()
    if !isfile(fpath)
        cand1 = joinpath(dirname(Sys.BINDIR), "assets", "fonts", "DejaVuSans.ttf")
        cand2 = joinpath(@__DIR__, "..", "assets", "fonts", "DejaVuSans.ttf")
        fpath = isfile(cand1) ? cand1 : (isfile(cand2) ? cand2 : "")
    end
    if !isfile(mpath)
        cand1 = joinpath(dirname(Sys.BINDIR), "assets", "fonts", "DejaVuSansMono.ttf")
        cand2 = joinpath(@__DIR__, "..", "assets", "fonts", "DejaVuSansMono.ttf")
        mpath = isfile(cand1) ? cand1 : (isfile(cand2) ? cand2 : "")
    end
    isempty(fpath) && return empty_sdf_atlas()
    return load_sdf_font(fpath; mono_path = mpath)
end

function render_screenshot(
        path::String;
        scenario::Int32 = Int32(SCENARIO_DIPOLE),
        width::Int = 1280,
        height::Int = 800,
        light_mode::Bool = false,
        setup_mode::Int32 = Int32(SETUP_PRESET),
        sidebar_tab::Int32 = Int32(1),
        bc_kind::Int32 = Int32(BC_OPEN),
        field_source::Int32 = Int32(FIELD_PRESET),
        plot_mode::Int32 = Int32(1),
        file_path::String = "",
    )::Bool
    atlas = _load_gui_atlas()

    inp = InputState()
    ui = UIContext(atlas, inp)
    list = DrawList(65536)
    fb = Framebuffer(width, height)
    app = AppState(;
        scenario = scenario,
        light_mode = light_mode,
        setup_mode = setup_mode,
        sidebar_tab = sidebar_tab,
        bc_kind = bc_kind,
        field_source = field_source,
        plot_mode = plot_mode,
        file_path = file_path,
    )
    metrics = AppMetrics()
    metrics.fps = 60.0f0

    for _ in 1:2
        render_app!(list, app, ui, Float32(width), Float32(height), metrics)
    end

    bg = light_mode ? light_theme().bg : dark_theme().bg
    clear!(fb, bg)
    execute!(fb, list, atlas)
    return export_png(path, fb)
end

function _parse_cli_int64(s::String, start_pos::Int, default_val::Int64)::Int64
    n = ncodeunits(s)
    start_pos > n && return default_val
    val = Int64(0)
    @inbounds for i in start_pos:n
        b = codeunit(s, i)
        if b >= UInt8('0') && b <= UInt8('9')
            val = val * Int64(10) + Int64(b - UInt8('0'))
        else
            return default_val
        end
    end
    return val
end

function _substr_after(s::String, prefix_len::Int)::String
    n = ncodeunits(s)
    n <= prefix_len && return ""
    buf = Vector{UInt8}(undef, n - prefix_len)
    @inbounds for i in 1:(n - prefix_len)
        buf[i] = codeunit(s, prefix_len + i)
    end
    return String(buf)
end

function _parse_cli_args(args::Vector{String})
    headless = false
    cpu = false
    frames = Int64(0)
    scenario = Int32(SCENARIO_DIPOLE)
    screenshot = ""
    light_mode = false

    for arg in args
        if arg == "--headless"
            headless = true
        elseif arg == "--cpu"
            cpu = true
        elseif arg == "--light"
            light_mode = true
        elseif startswith(arg, "--frames=")
            frames = _parse_cli_int64(arg, 10, frames)
        elseif startswith(arg, "--scenario=")
            v = _parse_cli_int64(arg, 12, Int64(scenario))
            scenario = Int32(clamp(v, Int64(1), Int64(4)))
        elseif startswith(arg, "--screenshot=")
            screenshot = _substr_after(arg, 13)
        end
    end
    return (; headless, cpu, frames, scenario, screenshot, light_mode)
end

function run_gui(; args::Vector{String} = ARGS)::Cint
    opts = _parse_cli_args(args)
    if !isempty(opts.screenshot)
        ok = render_screenshot(
            opts.screenshot;
            scenario = opts.scenario,
            light_mode = opts.light_mode,
        )
        return ok ? Cint(0) : Cint(1)
    end

    app = AppState(; scenario = opts.scenario, light_mode = opts.light_mode)
    backend = opts.cpu ? BACKEND_CPU : BACKEND_GL
    frames = opts.headless && opts.frames == Int64(0) ? Int64(5) : opts.frames
    cfg = AppConfig(;
        title = "TestParticle.jl — Strata GUI",
        width = 1280,
        height = 800,
        backend = backend,
        headless = opts.headless,
        frames = frames,
        drawlist_cap = 65536,
    )
    return run_app!(app, render_app!; config = cfg, print_stats = false)
end
