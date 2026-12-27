const PLOT_MODE_NAMES = String[
    "Energy(t)", "|B|(t)", "X-Z Phase", "Field Slice", "Ensemble",
]
const ENSEMBLE_ACT_SELECT = widget_id("tp_ens_select")
const ENSEMBLE_ACT_ENABLE = widget_id("tp_ens_enable")
const THEME_DARK = Int32(1)
const THEME_LIGHT = Int32(2)
const THEME_STARSHIP = Int32(3)
const THEME_HIGH_CONTRAST = Int32(4)
const THEME_PRESET_NAMES = String["Dark", "Light", "Starship", "High Contrast"]
const DENSITY_NAMES = String["Compact", "Standard", "Comfortable"]
const AGENT_BTN_OFF = "Agent: Off"
const AGENT_BTN_READY = "Agent: Ready"
const AGENT_BTN_ACTIVE = "Agent: Active"
const SIDEBAR_TABS = String["Setup", "Solver", "EM Field", "Display"]
const INTERP_ORDER_NAMES = String["Linear", "Cubic"]
const SLICE_PLANE_NAMES = String["X-Y", "X-Z", "Y-Z"]
const SLICE_QTY_NAMES = String["|B|", "|E|"]
const HEADER_SCENARIO_CUSTOM = Int32(length(SCENARIO_NAMES) + 1)
const HEADER_SCENARIO_NAMES = String[SCENARIO_NAMES..., "Custom"]
const MAX_PARTICLES = 32
const PARTICLE_ROW_IDS = WidgetID[
    widget_id("tp_p_sel_" * string(i)) for i in 1:MAX_PARTICLES
]
const PARTICLE_CHK_IDS = WidgetID[
    widget_id("tp_p_chk_" * string(i)) for i in 1:MAX_PARTICLES
]

const FORMAT_SUMMARY_STR =
    "Grid coordinates & field values are embedded inside .vtk/.vti/.vtr files in SI " *
    "units (m, T, V/m). No separate grid file is needed."

const FORMAT_GUIDE_ITEMS = String[
    "1. Grid Info: Embedded inside .vtk, .vti, and .vtr files " *
        "(no separate grid file needed).",
    "2. Legacy .vtk (ASCII/BINARY): DATASET STRUCTURED_POINTS (DIMENSIONS, ORIGIN, " *
        "SPACING) or RECTILINEAR_GRID (DIMENSIONS, X/Y/Z_COORDINATES).",
    "3. VTK XML .vti / .vtr: ImageData (.vti) or RectilinearGrid (.vtr), ascii/binary/" *
        "appended, uncompressed or zlib (WriteVTK.jl & ParaView compatible).",
    "4. PointData Arrays: Required B or Bfield (3-comp) or scalars Bx, By, Bz " *
        "(Float32/Float64). Optional E or Efield or Ex, Ey, Ez (0 if omitted); x-fastest.",
    "5. Units: Coordinates in m, B in T, E in V/m.",
    "6. .field / .txt: Plain-text SI assignments to Bx/By/Bz (and optional Ex/Ey/Ez); " *
        "no grid required.",
]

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
    sol_spg::SpinBoxState
    sol_manual_dt::SpinBoxState
    sol_dt_min::SpinBoxState
    sol_dt_max::SpinBoxState
    sol_max_steps::SpinBoxState
    sol_ek_min::SpinBoxState
    sol_ek_max::SpinBoxState
    batch_count::SpinBoxState
    batch_min::SpinBoxState
    batch_max::SpinBoxState
    bx_lo::SpinBoxState
    by_lo::SpinBoxState
    bz_lo::SpinBoxState
    bx_hi::SpinBoxState
    by_hi::SpinBoxState
    bz_hi::SpinBoxState
    r_min::SpinBoxState
    r_max::SpinBoxState
end

function ControlSpinBoxes(c::CustomConfig, bc::BoundaryConfig, sc::SolverConfig)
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
        SpinBoxState(Float64(sc.steps_per_gyro); scientific = false),
        SpinBoxState(sc.manual_dt; scientific = true),
        SpinBoxState(sc.dt_min; scientific = true),
        SpinBoxState(sc.dt_max; scientific = true),
        SpinBoxState(Float64(sc.max_steps); scientific = false),
        SpinBoxState(sc.ek_min_ev; scientific = true),
        SpinBoxState(sc.ek_max_ev; scientific = true),
        SpinBoxState(5.0; scientific = false),
        SpinBoxState(15.0; scientific = false),
        SpinBoxState(85.0; scientific = false),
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

function _reset_spinbox_state!(st::SpinBoxState)::Nothing
    st.editing = false
    st.draft_dirty = false
    st.last_val = NaN
    return nothing
end

function _reset_particle_spinboxes!(sp::ControlSpinBoxes)::Nothing
    _reset_spinbox_state!(sp.x0)
    _reset_spinbox_state!(sp.y0)
    _reset_spinbox_state!(sp.z0)
    _reset_spinbox_state!(sp.vx0)
    _reset_spinbox_state!(sp.vy0)
    _reset_spinbox_state!(sp.vz0)
    _reset_spinbox_state!(sp.ek_ev)
    _reset_spinbox_state!(sp.pitch_deg)
    _reset_spinbox_state!(sp.azim_deg)
    _reset_spinbox_state!(sp.q_c)
    _reset_spinbox_state!(sp.m_kg)
    return nothing
end

function _reset_all_spinboxes!(sp::ControlSpinBoxes)::Nothing
    _reset_particle_spinboxes!(sp)
    _reset_spinbox_state!(sp.t_end)
    _reset_spinbox_state!(sp.steps_per_gyro)
    _reset_spinbox_state!(sp.sol_spg)
    _reset_spinbox_state!(sp.sol_manual_dt)
    _reset_spinbox_state!(sp.sol_dt_min)
    _reset_spinbox_state!(sp.sol_dt_max)
    _reset_spinbox_state!(sp.sol_max_steps)
    _reset_spinbox_state!(sp.sol_ek_min)
    _reset_spinbox_state!(sp.sol_ek_max)
    _reset_spinbox_state!(sp.batch_count)
    _reset_spinbox_state!(sp.batch_min)
    _reset_spinbox_state!(sp.batch_max)
    _reset_spinbox_state!(sp.bx_lo)
    _reset_spinbox_state!(sp.by_lo)
    _reset_spinbox_state!(sp.bz_lo)
    _reset_spinbox_state!(sp.bx_hi)
    _reset_spinbox_state!(sp.by_hi)
    _reset_spinbox_state!(sp.bz_hi)
    _reset_spinbox_state!(sp.r_min)
    _reset_spinbox_state!(sp.r_max)
    return nothing
end

mutable struct AppState
    params::SimParams
    custom::CustomConfig
    solver_cfg::SolverConfig
    bc::BoundaryConfig
    spins::ControlSpinBoxes
    data::TrajectoryData
    particles::Vector{ParticleSpec}
    selected_particle::Int32
    trajectories::Vector{TrajectoryData}
    traj_particle_indices::Vector{Int32}
    unified_bmin::Vec3
    unified_bmax::Vec3
    color_mode::Int32
    plot_scope::Int32
    batch_param::Int32
    batch_count::Int32
    batch_min::Float64
    batch_max::Float64
    batch_log::Bool
    cam::Camera3D
    setup_mode::Int32
    sidebar_tab::Int32
    field_source::Int32
    preset_field_idx::Int32
    field_bundle::ActiveFieldBundle
    code_buf::CodeBuffer
    file_path_buf::TextBuffer
    file_dialog::FileDialogState
    file_dialog_purpose::Int32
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
    theme_preset::Int32
    ui_density::Int32
    ui_scale::Float32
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
    particle_labels::Vector{String}
    selected_particle_hdr::String
    grid_info_lines::Vector{String}
    solver_summary_str::String
    err_str::String
    tgyro_str::String
    dt_used_str::String
    steps_str::String
    ensemble_str::String
    viewport_legend_str::String
    time_cap_str::String
    fate_str::String
    fate_badge_str::String
    status_msg::String
    export_format::Int32
    export_scope::Int32
    export_include_gc::Bool
    export_status_str::String
    export_status_is_err::Bool
    mcp::McpServer
    agent_modal_open::Bool
    agent_undo_stack::Vector{AgentSnapshot}
    agent_last_action::String
    agent_auto_start_pref::Bool
    toasts::ToastQueue
    ensemble_table::RichTable
    ensemble_row_pids::Vector{Int32}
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

@inline _is_light_theme(preset::Int32)::Bool = preset == THEME_LIGHT

function _resolve_base_theme(preset::Int32)::Theme
    preset == THEME_LIGHT && return light_theme()
    preset == THEME_STARSHIP && return starship_theme()
    preset == THEME_HIGH_CONTRAST && return high_contrast_theme()
    return dark_theme()
end

function _resolve_density(idx::Int32)::UIDensity
    idx == Int32(2) && return DENSITY_STANDARD
    idx == Int32(3) && return DENSITY_COMFORTABLE
    return DENSITY_COMPACT
end

function _sync_ui_theme_and_density!(ui::UIContext, app::AppState)::Nothing
    base_th = _resolve_base_theme(app.theme_preset)
    want_th = app.ui_scale == 1.0f0 ? base_th : scale_theme(base_th, app.ui_scale)
    if ui.theme != want_th
        set_theme!(ui, want_th)
    end
    want_den = _resolve_density(app.ui_density)
    if ui.tokens.density != want_den
        set_density!(ui, want_den)
    end
    return nothing
end

function _fate_badge_label(fate::ExitFate)::String
    fate == FATE_INNER_BOUNDARY && return "Absorbed (Inner)"
    fate == FATE_OUTER_BOUNDARY && return "Absorbed (Outer)"
    fate == FATE_OUTSIDE && return "Outside Domain"
    fate == FATE_MAX_STEPS && return "Max Steps"
    fate == FATE_ENERGY_LOW && return "Energy Low"
    fate == FATE_ENERGY_HIGH && return "Energy High"
    return "Active"
end

function _fate_label(fate::ExitFate)::String
    return "Fate: " * _fate_badge_label(fate)
end

function _solver_dt_bounds_err(sc::SolverConfig)::String
    if sc.use_dt_bounds && sc.dt_min > sc.dt_max
        return "dt min must be <= dt max."
    end
    return ""
end

function _solver_ek_bounds_err(sc::SolverConfig)::String
    if sc.stop_ek_min && sc.stop_ek_max && sc.ek_min_ev >= sc.ek_max_ev
        return "Ek min must be < Ek max."
    end
    return ""
end

function _boundary_validation_err(bc::BoundaryConfig)::String
    if bc.kind in (
            Int32(BC_ABSORBING_BOX),
            Int32(BC_REFLECTING_BOX),
            Int32(BC_PERIODIC_BOX),
        )
        if bc.lo.x >= bc.hi.x || bc.lo.y >= bc.hi.y || bc.lo.z >= bc.hi.z
            return "Box min must be < max on every axis."
        end
    elseif bc.kind == Int32(BC_ABSORBING_SHELL) && bc.r_min >= bc.r_max
        return "R min must be < R max."
    end
    return ""
end

function _batch_validation_err(app::AppState)::String
    if app.batch_param == Int32(BATCH_ENERGY) &&
            app.batch_log &&
            (app.batch_min <= 0.0 || app.batch_max <= 0.0)
        return "Log spacing requires Min > 0 and Max > 0."
    end
    return ""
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

function _safe_domain_series(views::Vector{PlotSeriesView})::PlotDomain
    isempty(views) && return PlotDomain(0.0, 1.0, 0.0, 1.0)
    xmin = Inf; xmax = -Inf
    ymin = Inf; ymax = -Inf
    for sv in views
        (isempty(sv.xs) || isempty(sv.ys)) && continue
        x0, x1 = extrema(sv.xs)
        y0, y1 = extrema(sv.ys)
        if isfinite(x0) && isfinite(x1) && isfinite(y0) && isfinite(y1)
            x0 < xmin && (xmin = x0)
            x1 > xmax && (xmax = x1)
            y0 < ymin && (ymin = y0)
            y1 > ymax && (ymax = y1)
        end
    end
    isfinite(xmin) || return PlotDomain(0.0, 1.0, 0.0, 1.0)
    dx = xmax - xmin
    dy = ymax - ymin
    px = dx > 1.0e-12 ? 0.03 * dx : max(0.1 * abs(xmin), 0.5)
    min_py = max(0.02 * max(abs(ymin), abs(ymax)), 1.0e-6)
    py = max(0.08 * dy, min_py)
    return PlotDomain(xmin - px, xmax + px, ymin - py, ymax + py)
end

function _rebuild_solver_summary!(app::AppState)::Nothing
    s_idx = clamp(Int(app.params.solver), 1, length(SOLVER_NAMES))
    sname = SOLVER_NAMES[s_idx]
    sc = app.solver_cfg
    if sc.step_mode == Int32(STEP_ADAPTIVE)
        app.solver_summary_str =
            sname * " | Adaptive (" * string(sc.steps_per_gyro) * "/gyro)"
    elseif sc.fixed_dt_mode == Int32(DT_MANUAL)
        app.solver_summary_str =
            sname * " | Fixed (dt=" * _fmt_sci(sc.manual_dt) * " s)"
    else
        app.solver_summary_str =
            sname * " | Fixed (" * string(sc.steps_per_gyro) * "/gyro)"
    end
    return nothing
end

function _rebuild_particle_ui_cache!(app::AppState)::Nothing
    n = length(app.particles)
    resize!(app.particle_labels, n)
    for i in 1:n
        sp_idx = clamp(Int(app.particles[i].species_idx), 1, length(CUSTOM_SPECIES_NAMES))
        app.particle_labels[i] = "#" * string(i) * " " * CUSTOM_SPECIES_NAMES[sp_idx]
    end
    sel = clamp(Int(app.selected_particle), 1, max(n, 1))
    app.selected_particle = Int32(sel)
    app.selected_particle_hdr = "Particle #" * string(sel)
    if n >= 1
        sync_custom_from_particle!(app.custom, app.particles[sel])
    end
    return nothing
end

function _update_field_ui_cache!(app::AppState)::Nothing
    app.grid_info_lines = format_grid_inspector_lines(app.field_bundle)
    return nothing
end

@inline function _fate_color(th::Theme, fate::ExitFate)::ColorRGBA
    fate == FATE_ACTIVE && return th.success
    (fate == FATE_ENERGY_LOW || fate == FATE_ENERGY_HIGH) && return th.danger
    return th.warning
end

function _make_ensemble_table()::RichTable
    cols = TableColumn[
        TableColumn("Particle"; width = 148.0f0, weight = 1.0f0, sortable = false),
        TableColumn("Fate"; width = 132.0f0, sortable = false),
        TableColumn(
            "Steps"; width = 76.0f0, align = ALIGN_END, sortable = false, mono = true,
        ),
        TableColumn(
            "Sim Time"; width = 114.0f0, align = ALIGN_END, sortable = false, mono = true,
        ),
        TableColumn(
            "|ΔE/E₀|"; width = 94.0f0, align = ALIGN_END, sortable = false, mono = true,
        ),
        TableColumn(
            "Final KE"; width = 104.0f0, align = ALIGN_END, sortable = false, mono = true,
        ),
        TableColumn("Action"; width = 82.0f0, sortable = false),
    ]
    return RichTable(cols, TableRow[]; sticky_columns = 1)
end

function _sync_ensemble_selection!(app::AppState)::Nothing
    st = app.ensemble_table.state
    if app.setup_mode == Int32(SETUP_CUSTOM)
        @inbounds for ridx in eachindex(app.ensemble_row_pids)
            if app.ensemble_row_pids[ridx] == app.selected_particle &&
                    ridx <= length(app.ensemble_table.rows) &&
                    app.ensemble_table.rows[ridx].group === nothing
                table_select_row!(st, ridx)
                return nothing
            end
        end
    end
    table_clear_selection!(st)
    return nothing
end

function _rebuild_ensemble_table!(app::AppState)::Nothing
    th = _resolve_base_theme(app.theme_preset)
    is_light = _is_light_theme(app.theme_preset)
    is_custom = app.setup_mode == Int32(SETUP_CUSTOM)
    show_select_act = is_custom && length(app.particles) > 1
    rows = app.ensemble_table.rows
    pids = app.ensemble_row_pids
    empty!(rows)
    empty!(pids)

    push!(rows, table_group("Traced Particles"))
    push!(pids, Int32(0))
    for k in eachindex(app.trajectories)
        dk = app.trajectories[k]
        pid = k <= length(app.traj_particle_indices) ?
            app.traj_particle_indices[k] : Int32(k)
        pcol = _particle_color(Int(pid), is_light)
        prim = if is_custom
            Int(pid) <= length(app.particle_labels) ?
                app.particle_labels[Int(pid)] : ("#" * string(pid))
        else
            sp_idx = clamp(Int(app.params.species), 1, length(SPECIES_NAMES))
            "#1 " * SPECIES_NAMES[sp_idx]
        end
        sec = if is_custom && Int(pid) <= length(app.particles)
            p = app.particles[Int(pid)]
            if p.ic_mode == Int32(IC_PITCH_ENERGY)
                _fmt_sci(p.ek_ev) * " eV, " *
                    string(round(p.pitch_deg; digits = 1)) * "°"
            else
                "(" * string(round(p.x0; digits = 1)) * ", " *
                    string(round(p.y0; digits = 1)) * ", " *
                    string(round(p.z0; digits = 1)) * ") m"
            end
        else
            SCENARIO_NAMES[clamp(Int(app.params.scenario), 1, length(SCENARIO_NAMES))]
        end
        frac = dk.t_requested > 0.0 ?
            clamp(Float32(dk.t_simulated / dk.t_requested), 0.0f0, 1.0f0) : 1.0f0
        ke_str = isempty(dk.energy) ? "N/A" :
            (_fmt_sci(dk.energy[end]) * " " * dk.energy_unit)
        act_cell = if show_select_act
            TableCell(
                pid == app.selected_particle ? "Active" : "Focus";
                action = ENSEMBLE_ACT_SELECT, color = pcol,
            )
        else
            TableCell("—")
        end
        push!(
            rows,
            TableRow(
                TableCell[
                    TableCell(prim; secondary = sec, color = pcol),
                    TableCell(
                        _fate_badge_label(dk.exit_fate);
                        badge = true, color = _fate_color(th, dk.exit_fate),
                    ),
                    TableCell(string(dk.steps_taken)),
                    TableCell(
                        _fmt_sci(dk.t_simulated) * " s"; progress = frac, color = pcol,
                    ),
                    TableCell(dk.has_energy_err ? _fmt_sci(dk.rel_energy_err) : "N/A"),
                    TableCell(ke_str),
                    act_cell,
                ],
            ),
        )
        push!(pids, pid)
    end

    if is_custom
        has_disabled = false
        for p in app.particles
            if !p.enabled
                has_disabled = true
                break
            end
        end
        if has_disabled
            push!(rows, table_group("Disabled Particles"))
            push!(pids, Int32(0))
            for i in eachindex(app.particles)
                p = app.particles[i]
                p.enabled && continue
                lbl = i <= length(app.particle_labels) ?
                    app.particle_labels[i] : ("#" * string(i))
                push!(
                    rows,
                    TableRow(
                        TableCell[
                            TableCell(lbl; secondary = "Skipped", color = th.text_muted),
                            TableCell("Disabled"; badge = true, color = th.text_muted),
                            TableCell("0"),
                            TableCell("0 s"),
                            TableCell("N/A"),
                            TableCell("N/A"),
                            TableCell("Enable"; action = ENSEMBLE_ACT_ENABLE),
                        ],
                    ),
                )
                push!(pids, Int32(i))
            end
        end
    end

    table_refresh!(app.ensemble_table)
    _sync_ensemble_selection!(app)
    return nothing
end

function _update_diagnostic_strings!(app::AppState)::Nothing
    d = app.data
    app.err_str = d.has_energy_err ?
        ("|ΔE/E₀|: " * _fmt_sci(d.rel_energy_err)) :
        "|ΔE/E₀|: N/A"
    app.tgyro_str = "T_gyro: " * _fmt_sci(d.t_gyro) * " s"
    app.fate_badge_str = _fate_badge_label(d.exit_fate)
    app.fate_str = "Fate: " * app.fate_badge_str
    app.dt_used_str = if d.was_adaptive
        "dt: " * _fmt_sci(d.dt_min_used) * ".." * _fmt_sci(d.dt_max_used) * " s"
    else
        "dt: " * _fmt_sci(d.dt_used) * " s"
    end
    app.steps_str = "Steps: " * string(d.steps_taken)
    n_tr = length(app.trajectories)
    if n_tr > 1
        n_act = 0
        n_abs = 0
        n_cap = 0
        n_el = 0
        n_eh = 0
        for tk in app.trajectories
            f = tk.exit_fate
            if f == FATE_ACTIVE
                n_act += 1
            elseif f == FATE_MAX_STEPS
                n_cap += 1
            elseif f == FATE_ENERGY_LOW
                n_el += 1
            elseif f == FATE_ENERGY_HIGH
                n_eh += 1
            else
                n_abs += 1
            end
        end
        app.ensemble_str = "Ensemble (" * string(n_tr) * "): " *
            string(n_act) * " active, " * string(n_abs) * " exit" *
            (n_cap > 0 ? (", " * string(n_cap) * " maxstep") : "") *
            ((n_el + n_eh) > 0 ? (", " * string(n_el + n_eh) * " E-cut") : "")
        app.viewport_legend_str = "Particles (" * string(n_tr) * ")"
    else
        app.ensemble_str = ""
        app.viewport_legend_str = "Full Orbit"
    end
    app.time_cap_str = if d.time_capped
        "t capped: " * _fmt_sci(d.t_simulated) * " / " *
            string(round(d.t_requested; digits = 2)) * " s"
    else
        ""
    end
    return nothing
end

function _sync_selected_trajectory!(app::AppState)::Nothing
    if !isempty(app.trajectories)
        sel_pos = 0
        for k in eachindex(app.traj_particle_indices)
            if app.traj_particle_indices[k] == app.selected_particle
                sel_pos = k
                break
            end
        end
        app.data = sel_pos > 0 ? app.trajectories[sel_pos] : app.trajectories[1]
    end
    _update_diagnostic_strings!(app)
    update_plot_views!(app)
    _rebuild_ensemble_table!(app)
    return nothing
end

function _select_particle!(app::AppState, idx::Int32)::Nothing
    n = length(app.particles)
    n == 0 && return nothing
    sel = Int32(clamp(Int(idx), 1, n))
    app.selected_particle = sel
    _reset_particle_spinboxes!(app.spins)
    _rebuild_particle_ui_cache!(app)
    _sync_selected_trajectory!(app)
    return nothing
end

function update_plot_views!(app::AppState)::Nothing
    d = app.data
    empty!(app.series_views)
    is_light = _is_light_theme(app.theme_preset)
    col1 = is_light ? rgba(2, 132, 199) : rgba(56, 189, 248)
    col2 = is_light ? rgba(217, 119, 6) : rgba(251, 146, 60)
    multi = length(app.trajectories) > 1 && app.plot_scope == Int32(1)

    if app.plot_mode == Int32(1)
        if multi
            for k in eachindex(app.trajectories)
                dk = app.trajectories[k]
                p_idx = k <= length(app.traj_particle_indices) ?
                    Int(app.traj_particle_indices[k]) : k
                lbl = p_idx <= length(app.particle_labels) ?
                    app.particle_labels[p_idx] : "Particle"
                sw = Int32(p_idx) == app.selected_particle ? 2.2f0 : 1.5f0
                push!(
                    app.series_views,
                    PlotSeriesView(
                        dk.ts, dk.energy, _particle_color(p_idx, is_light);
                        label = lbl, stroke_w = sw,
                    ),
                )
            end
            dom = _safe_domain_series(app.series_views)
        else
            push!(
                app.series_views,
                PlotSeriesView(
                    d.ts, d.energy, col1;
                    label = "KE [" * d.energy_unit * "]", stroke_w = 2.0f0,
                ),
            )
            dom = _safe_domain(d.ts, d.energy)
        end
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
        if multi
            for k in eachindex(app.trajectories)
                dk = app.trajectories[k]
                p_idx = k <= length(app.traj_particle_indices) ?
                    Int(app.traj_particle_indices[k]) : k
                lbl = p_idx <= length(app.particle_labels) ?
                    app.particle_labels[p_idx] : "Particle"
                sw = Int32(p_idx) == app.selected_particle ? 2.2f0 : 1.5f0
                push!(
                    app.series_views,
                    PlotSeriesView(
                        dk.ts, dk.bmag, _particle_color(p_idx, is_light);
                        label = lbl, stroke_w = sw,
                    ),
                )
            end
            dom = _safe_domain_series(app.series_views)
        else
            push!(
                app.series_views,
                PlotSeriesView(
                    d.ts, d.bmag, col2;
                    label = "|B| [" * d.b_unit * "]", stroke_w = 2.0f0,
                ),
            )
            dom = _safe_domain(d.ts, d.bmag)
        end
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
        if multi
            for k in eachindex(app.trajectories)
                dk = app.trajectories[k]
                p_idx = k <= length(app.traj_particle_indices) ?
                    Int(app.traj_particle_indices[k]) : k
                lbl = p_idx <= length(app.particle_labels) ?
                    app.particle_labels[p_idx] : "Particle"
                sw = Int32(p_idx) == app.selected_particle ? 2.2f0 : 1.5f0
                push!(
                    app.series_views,
                    PlotSeriesView(
                        dk.xs, dk.zs, _particle_color(p_idx, is_light);
                        label = lbl, stroke_w = sw,
                    ),
                )
            end
            if d.has_gc && app.params.show_gc && !isempty(d.gc_xs)
                gc_col = is_light ? rgba(225, 29, 72) : rgba(244, 63, 94)
                push!(
                    app.series_views,
                    PlotSeriesView(
                        d.gc_xs, d.gc_zs, gc_col;
                        label = "Guiding Center", stroke_w = 2.2f0,
                    ),
                )
            end
            dom = _safe_domain_series(app.series_views)
        else
            push!(
                app.series_views,
                PlotSeriesView(
                    d.xs, d.zs, col1;
                    label = "Full Orbit", stroke_w = 1.6f0,
                ),
            )
            if d.has_gc && app.params.show_gc && !isempty(d.gc_xs)
                gc_col = is_light ? rgba(225, 29, 72) : rgba(244, 63, 94)
                push!(
                    app.series_views,
                    PlotSeriesView(
                        d.gc_xs, d.gc_zs, gc_col;
                        label = "Guiding Center", stroke_w = 2.2f0,
                    ),
                )
            end
            dom = _safe_domain(d.xs, d.zs)
        end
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
        isempty(app.particles) && push!(app.particles, particle_from_custom(app.custom))
        umin, umax, err = run_custom_ensemble!(
            app.trajectories,
            app.traj_particle_indices,
            app.params,
            app.custom,
            app.particles,
            app.bc,
            app.field_bundle;
            solver_cfg = app.solver_cfg,
            selected_particle = app.selected_particle,
        )
        if !isempty(err)
            if isempty(app.trajectories)
                push!(app.trajectories, TrajectoryData())
                resize!(app.traj_particle_indices, 1)
                app.traj_particle_indices[1] = app.selected_particle
                app.unified_bmin = app.trajectories[1].bounds_min
                app.unified_bmax = app.trajectories[1].bounds_max
            end
            app.data = app.trajectories[1]
            app.data.error_msg = err
        else
            app.unified_bmin = umin
            app.unified_bmax = umax
            sel_pos = 0
            for k in eachindex(app.traj_particle_indices)
                if app.traj_particle_indices[k] == app.selected_particle
                    sel_pos = k
                    break
                end
            end
            app.data = sel_pos > 0 ? app.trajectories[sel_pos] : app.trajectories[1]
        end
    else
        if length(app.trajectories) != 1
            resize!(app.trajectories, 1)
            app.trajectories[1] = TrajectoryData()
        end
        app.data = app.trajectories[1]
        resize!(app.traj_particle_indices, 1)
        app.traj_particle_indices[1] = Int32(1)
        run_simulation!(app.data, app.params, app.bc; solver_cfg = app.solver_cfg)
        app.unified_bmin = app.data.bounds_min
        app.unified_bmax = app.data.bounds_max
    end

    _update_diagnostic_strings!(app)
    update_plot_views!(app)
    _rebuild_ensemble_table!(app)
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
        app.unified_bmin,
        app.unified_bmax,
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
        theme_preset::Int32 = THEME_DARK,
        ui_density::Int32 = Int32(1),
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
    solver_cfg = SolverConfig()
    if scenario == Int32(SCENARIO_DIPOLE) || scenario == Int32(SCENARIO_XLINE)
        solver_cfg.steps_per_gyro = Int32(25)
    else
        solver_cfg.steps_per_gyro = Int32(40)
    end
    bc = BoundaryConfig()
    bc.kind = bc_kind
    spins = ControlSpinBoxes(custom, bc, solver_cfg)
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
    particles = ParticleSpec[particle_from_custom(custom)]
    trajectories = TrajectoryData[data]
    traj_particle_indices = Int32[1]
    dom = PlotDomain(0.0, 1.0, 0.0, 1.0)
    pcfg = PlotConfig(; default_domain = dom)
    app = AppState(
        params,
        custom,
        solver_cfg,
        bc,
        spins,
        data,
        particles,
        Int32(1),
        trajectories,
        traj_particle_indices,
        Vec3(-1.0, -1.0, -1.0),
        Vec3(1.0, 1.0, 1.0),
        Int32(1),
        Int32(1),
        Int32(BATCH_PITCH),
        Int32(5),
        15.0,
        85.0,
        false,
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
        Int32(clamp(Int(theme_preset), 1, length(THEME_PRESET_NAMES))),
        Int32(clamp(Int(ui_density), 1, length(DENSITY_NAMES))),
        1.0f0,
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
        String["#1 Proton"],
        "Particle #1",
        format_grid_inspector_lines(bundle),
        "",
        "|ΔE/E₀|: 0.00e0",
        "T_gyro: 0.00e0 s",
        "dt: 0.00e0 s",
        "Steps: 0",
        "",
        "Full Orbit",
        "",
        "Fate: Active",
        "Active",
        "Ready",
        Int32(1),
        Int32(1),
        true,
        "",
        false,
        McpServer(),
        false,
        AgentSnapshot[],
        "",
        false,
        ToastQueue(8),
        _make_ensemble_table(),
        Int32[],
    )
    _rebuild_solver_summary!(app)
    _rebuild_particle_ui_cache!(app)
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
        units::String = "",
        scientific::Bool = false,
    )::Tuple{Float64, Bool}
    m = density_metrics(ui)
    ctrl_h = max(m.button_h - 2.0f0, 24.0f0)
    begin_hstack!(ui; gap = m.spacing, align = ALIGN_CENTER, weight = 0.0f0)
    ui_label!(ui, label; size_px = 12.0f0, color = ui.theme.text_muted)
    ui_spacer!(ui; weight = 1.0f0)
    new_v, committed = ui_spinbox!(
        ui, widget_id(id_name), st, val, min_v, max_v;
        step = step, units = units, scientific = scientific,
        horizontal = true, width = 166.0f0, height = ctrl_h,
    )
    end_container!(ui)
    return new_v, committed
end

function _render_preset_controls!(ui::UIContext, app::AppState)::Nothing
    th = ui.theme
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

    ui_label!(
        ui, app.solver_summary_str; size_px = 11.0f0, mono = true, color = th.text_muted,
    )
    return nothing
end

function _mark_solver_edited!(app::AppState)::Nothing
    app.solver_cfg.user_edited = true
    _rebuild_solver_summary!(app)
    if app.setup_mode == Int32(SETUP_PRESET) || app.auto_run
        app.dirty = true
    end
    return nothing
end

function _render_solver_tab!(ui::UIContext, app::AppState)::Nothing
    th = ui.theme
    sc = app.solver_cfg
    sp = app.spins
    m = density_metrics(ui)
    ctrl_h = max(m.button_h, 26.0f0)

    ui_label!(ui, "Particle Pusher"; size_px = 12.0f0, color = th.text_muted)
    pusher_id = widget_id("tp_sol_pusher")
    new_solver = ui_dropdown!(
        ui, pusher_id, app.params.solver, SOLVER_NAMES;
        width = 230.0f0, height = ctrl_h,
    )
    ui_tooltip!(
        ui, pusher_id,
        "Boris / MB4 / MB6 (symplectic) or Vay / HigueraCary (relativistic exact ExB)",
    )
    if new_solver != app.params.solver
        app.params.solver = new_solver
        _rebuild_solver_summary!(app)
        if app.setup_mode == Int32(SETUP_PRESET) || app.auto_run
            app.dirty = true
        end
    end
    if app.params.solver == Int32(SOLVER_VAY)
        ui_label!(
            ui, "Relativistic (Vay 2008): exact ExB drift.";
            size_px = 11.0f0, color = th.text_muted,
        )
    elseif app.params.solver == Int32(SOLVER_HIGUERA_CARY)
        ui_label!(
            ui, "Relativistic (Higuera-Cary 2017): volume-preserving.";
            size_px = 11.0f0, color = th.text_muted,
        )
    end

    ui_label!(ui, "Time Stepping"; size_px = 12.0f0, color = th.text_muted)
    sm_id = widget_id("tp_sol_stepmode")
    new_sm = ui_segmented!(
        ui, sm_id, STEP_MODE_NAMES, sc.step_mode;
        height = ctrl_h,
    )
    ui_tooltip!(ui, sm_id, "Fixed dt or local-gyroperiod adaptive time stepping")
    if new_sm != sc.step_mode
        sc.step_mode = new_sm
        _mark_solver_edited!(app)
    end

    if sc.step_mode == Int32(STEP_FIXED)
        ui_label!(ui, "Fixed dt Source"; size_px = 11.0f0, color = th.text_muted)
        new_fm = ui_segmented!(
            ui, widget_id("tp_sol_fdtmode"), FIXED_DT_MODE_NAMES, sc.fixed_dt_mode;
            height = max(ctrl_h - 2.0f0, 24.0f0),
        )
        if new_fm != sc.fixed_dt_mode
            sc.fixed_dt_mode = new_fm
            _mark_solver_edited!(app)
        end

        if sc.fixed_dt_mode == Int32(DT_AUTO_GYRO)
            nv, ok = _spin_row!(
                ui, "tp_sol_spg", "Steps/gyro", sp.sol_spg,
                Float64(sc.steps_per_gyro), 4.0, 500.0; step = 5.0,
            )
            ui_tooltip!(
                ui, widget_id("tp_sol_spg"),
                "Number of integration steps per local gyroperiod T_gyro",
            )
            if ok
                sc.steps_per_gyro = Int32(round(Int, nv))
                app.custom.steps_per_gyro = sc.steps_per_gyro
                _mark_solver_edited!(app)
            end
        else
            nv, ok = _spin_row!(
                ui, "tp_sol_mdt", "dt", sp.sol_manual_dt,
                sc.manual_dt, 1.0e-12, 1.0e4;
                step = 1.0e-4, units = "s", scientific = true,
            )
            if ok
                sc.manual_dt = nv
                _mark_solver_edited!(app)
            end
        end
    else
        nv, ok = _spin_row!(
            ui, "tp_sol_spg_ad", "Steps/gyro", sp.sol_spg,
            Float64(sc.steps_per_gyro), 4.0, 500.0; step = 5.0,
        )
        ui_tooltip!(
            ui, widget_id("tp_sol_spg_ad"),
            "Number of integration steps per local gyroperiod T_gyro",
        )
        if ok
            sc.steps_per_gyro = Int32(round(Int, nv))
            app.custom.steps_per_gyro = sc.steps_per_gyro
            _mark_solver_edited!(app)
        end
        ui_label!(
            ui, "Tracks local T_gyro(r, t) at every step.";
            size_px = 11.0f0, color = th.text_muted,
        )
        new_bnds = ui_checkbox!(
            ui, widget_id("tp_sol_dt_bnds"), "Clamp dt bounds", sc.use_dt_bounds;
            height = 24.0f0,
        )
        if new_bnds != sc.use_dt_bounds
            sc.use_dt_bounds = new_bnds
            _mark_solver_edited!(app)
        end
        if sc.use_dt_bounds
            begin_field!(ui, "dt Bounds")
            nv1, ok1 = _spin_row!(
                ui, "tp_sol_dtmin", "dt min", sp.sol_dt_min,
                sc.dt_min, 1.0e-15, 1.0e3;
                step = 1.0e-9, units = "s", scientific = true,
            )
            ok1 && (sc.dt_min = nv1; _mark_solver_edited!(app))
            nv2, ok2 = _spin_row!(
                ui, "tp_sol_dtmax", "dt max", sp.sol_dt_max,
                sc.dt_max, 1.0e-12, 1.0e4;
                step = 0.05, units = "s", scientific = true,
            )
            ok2 && (sc.dt_max = nv2; _mark_solver_edited!(app))
            end_field!(ui; error = _solver_dt_bounds_err(sc), message_width = 230.0f0)
        end
    end

    ui_separator!(ui; label = "Stopping Criteria")
    nv_ms, ok_ms = _spin_row!(
        ui, "tp_sol_maxsteps", "Max steps", sp.sol_max_steps,
        Float64(sc.max_steps), 100.0, 2_000_000.0; step = 5000.0,
    )
    if ok_ms
        sc.max_steps = Int64(round(Int64, nv_ms))
        app.custom.max_nt = sc.max_steps
        _mark_solver_edited!(app)
    end

    new_emin = ui_checkbox!(
        ui, widget_id("tp_sol_use_emin"), "Stop if Ek < min", sc.stop_ek_min;
        height = 24.0f0,
    )
    if new_emin != sc.stop_ek_min
        sc.stop_ek_min = new_emin
        _mark_solver_edited!(app)
    end
    new_emax = ui_checkbox!(
        ui, widget_id("tp_sol_use_emax"), "Stop if Ek > max", sc.stop_ek_max;
        height = 24.0f0,
    )
    if new_emax != sc.stop_ek_max
        sc.stop_ek_max = new_emax
        _mark_solver_edited!(app)
    end
    if sc.stop_ek_min || sc.stop_ek_max
        begin_field!(ui, "Energy Cutoffs")
        if sc.stop_ek_min
            nv_el, ok_el = _spin_row!(
                ui, "tp_sol_ekmin", "Ek min", sp.sol_ek_min,
                sc.ek_min_ev, 1.0e-12, 1.0e12;
                step = 10.0, units = "eV", scientific = true,
            )
            ok_el && (sc.ek_min_ev = nv_el; _mark_solver_edited!(app))
        end
        if sc.stop_ek_max
            nv_eh, ok_eh = _spin_row!(
                ui, "tp_sol_ekmax", "Ek max", sp.sol_ek_max,
                sc.ek_max_ev, 1.0e-12, 1.0e12;
                step = 1.0e4, units = "eV", scientific = true,
            )
            ok_eh && (sc.ek_max_ev = nv_eh; _mark_solver_edited!(app))
        end
        end_field!(ui; error = _solver_ek_bounds_err(sc), message_width = 230.0f0)
    end

    ui_label!(
        ui, app.solver_summary_str; size_px = 11.0f0, mono = true, color = th.text_muted,
    )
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

function _default_batch_range!(app::AppState, param::Int32)::Nothing
    p = isempty(app.particles) ? particle_from_custom(app.custom) :
        app.particles[clamp(Int(app.selected_particle), 1, length(app.particles))]
    if param == Int32(BATCH_PITCH)
        app.batch_min = 15.0; app.batch_max = 85.0
    elseif param == Int32(BATCH_ENERGY)
        app.batch_min = 1.0e3; app.batch_max = 1.0e5
    elseif param == Int32(BATCH_PHASE)
        app.batch_min = 0.0; app.batch_max = 315.0
    elseif param == Int32(BATCH_X)
        app.batch_min = p.x0 - 2.0; app.batch_max = p.x0 + 2.0
    elseif param == Int32(BATCH_Y)
        app.batch_min = p.y0 - 2.0; app.batch_max = p.y0 + 2.0
    else
        app.batch_min = p.z0 - 2.0; app.batch_max = p.z0 + 2.0
    end
    _reset_spinbox_state!(app.spins.batch_min)
    _reset_spinbox_state!(app.spins.batch_max)
    return nothing
end

function _render_custom_controls!(ui::UIContext, app::AppState)::Nothing
    th = ui.theme
    c = app.custom
    sp = app.spins
    m = density_metrics(ui)
    sm_h = max(m.button_h - 4.0f0, 22.0f0)
    is_light = _is_light_theme(app.theme_preset)

    ui_label!(ui, "Orbit Model"; size_px = 12.0f0, color = th.text_muted)
    m_idx = c.relativistic ? Int32(2) : Int32(1)
    new_m = ui_segmented!(
        ui, widget_id("tp_c_model"), MODEL_NAMES, m_idx; height = sm_h + 2.0f0,
    )
    if new_m != m_idx
        c.relativistic = (new_m == Int32(2))
        _mark_custom_edited!(app)
    end
    if !c.relativistic && _is_relativistic_pusher(app.params.solver)
        ui_label!(
            ui, "Relativistic active (required by selected pusher).";
            size_px = 11.0f0, color = th.text_muted,
        )
    end

    nv_t, ok_t = _spin_row!(
        ui, "tp_c_tend", "Time", sp.t_end, c.t_end, 1.0e-6, 1.0e4;
        step = 5.0, units = "s",
    )
    ok_t && (c.t_end = nv_t; _mark_custom_edited!(app))

    if isempty(app.particles)
        push!(app.particles, particle_from_custom(c))
        _rebuild_particle_ui_cache!(app)
    end
    sel = clamp(Int(app.selected_particle), 1, length(app.particles))
    app.selected_particle = Int32(sel)
    p = app.particles[sel]
    at_max = length(app.particles) >= MAX_PARTICLES
    at_min = length(app.particles) <= 1

    ui_separator!(ui; label = "Particles")
    begin_button_group!(ui; gap = 0.0f0, weight = 0.0f0)
    if ui_button!(
            ui, widget_id("tp_p_add"), "Add";
            variant = VARIANT_SECONDARY, icon = ICON_PLUS, disabled = at_max,
            min_w = 58.0f0, height = sm_h, weight = 1.0f0,
        )
        if !at_max
            np = copy_particle(p)
            np.enabled = true
            push!(app.particles, np)
            app.selected_particle = Int32(length(app.particles))
            _reset_particle_spinboxes!(sp)
            _rebuild_particle_ui_cache!(app)
            _mark_custom_edited!(app)
        end
    end
    if ui_button!(
            ui, widget_id("tp_p_dup"), "Dup";
            variant = VARIANT_SECONDARY, icon = ICON_COPY, disabled = at_max,
            min_w = 56.0f0, height = sm_h, weight = 1.0f0,
        )
        if !at_max
            np = copy_particle(p)
            np.z0 += 0.25
            np.enabled = true
            push!(app.particles, np)
            app.selected_particle = Int32(length(app.particles))
            _reset_particle_spinboxes!(sp)
            _rebuild_particle_ui_cache!(app)
            _mark_custom_edited!(app)
        end
    end
    if ui_button!(
            ui, widget_id("tp_p_del"), "Del";
            variant = at_min ? VARIANT_SECONDARY : VARIANT_DESTRUCTIVE,
            icon = ICON_TRASH, disabled = at_min,
            min_w = 56.0f0, height = sm_h, weight = 1.0f0,
        )
        if !at_min
            deleteat!(app.particles, sel)
            app.selected_particle = Int32(clamp(sel, 1, length(app.particles)))
            _reset_particle_spinboxes!(sp)
            _rebuild_particle_ui_cache!(app)
            _mark_custom_edited!(app)
        end
    end
    end_button_group!(ui)

    n_p = length(app.particles)
    for i in 1:min(n_p, MAX_PARTICLES)
        pi = app.particles[i]
        is_sel = (i == sel)
        begin_hstack!(ui; gap = 4.0f0, align = ALIGN_CENTER, weight = 0.0f0)
        new_en = ui_checkbox!(
            ui, PARTICLE_CHK_IDS[i], "", pi.enabled; height = 22.0f0,
        )
        if new_en != pi.enabled
            pi.enabled = new_en
            _mark_custom_edited!(app)
        end
        lbl = i <= length(app.particle_labels) ? app.particle_labels[i] : "Particle"
        pcol = _particle_color(i, is_light)
        ui_rect!(ui, pcol; radius = 3.0f0, width = 8.0f0, height = 14.0f0)
        if ui_button!(
                ui, PARTICLE_ROW_IDS[i], lbl;
                variant = is_sel ? VARIANT_SUBTLE : VARIANT_GHOST,
                selected = is_sel,
                text_color = th.text,
                min_w = 110.0f0, height = sm_h, weight = 1.0f0,
                font_size = 11.0f0, text_align = TEXT_START,
            )
            _select_particle!(app, Int32(i))
        end
        end_container!(ui)
    end

    if begin_section!(
            ui, widget_id("tp_batch_sec"), "Batch Generator"; default_open = false,
        )
        new_bp = ui_dropdown!(
            ui, widget_id("tp_b_param"), app.batch_param, BATCH_PARAM_NAMES;
            width = 210.0f0, height = sm_h + 2.0f0,
        )
        if new_bp != app.batch_param
            app.batch_param = new_bp
            _default_batch_range!(app, new_bp)
        end
        nv_cnt, ok_cnt = _spin_row!(
            ui, "tp_b_cnt", "Count", sp.batch_count,
            Float64(app.batch_count), 2.0, Float64(MAX_PARTICLES); step = 1.0,
        )
        ok_cnt && (app.batch_count = Int32(round(Int, nv_cnt)))

        use_sci = app.batch_param == Int32(BATCH_ENERGY)
        batch_err = _batch_validation_err(app)
        begin_field!(ui, "Sweep Range")
        nv_min, ok_min = _spin_row!(
            ui, "tp_b_min", "Min", sp.batch_min,
            app.batch_min, -1.0e9, 1.0e9; step = 5.0, scientific = use_sci,
        )
        ok_min && (app.batch_min = nv_min)
        nv_max, ok_max = _spin_row!(
            ui, "tp_b_max", "Max", sp.batch_max,
            app.batch_max, -1.0e9, 1.0e9; step = 5.0, scientific = use_sci,
        )
        ok_max && (app.batch_max = nv_max)
        if app.batch_param == Int32(BATCH_ENERGY)
            app.batch_log = ui_checkbox!(
                ui, widget_id("tp_b_log"), "Log spacing", app.batch_log; height = 22.0f0,
            )
            batch_err = _batch_validation_err(app)
        end
        end_field!(ui; error = batch_err, message_width = 210.0f0)

        begin_button_group!(ui; gap = 0.0f0, weight = 0.0f0)
        if ui_button!(
                ui, widget_id("tp_b_replace"), "Replace";
                variant = VARIANT_SECONDARY, invalid = !isempty(batch_err),
                min_w = 80.0f0, height = sm_h, weight = 1.0f0,
            )
            if isempty(batch_err)
                gen = generate_particle_batch(
                    p, app.batch_param, Int(app.batch_count),
                    app.batch_min, app.batch_max;
                    log_scale = app.batch_log,
                )
                app.particles = gen
                app.selected_particle = Int32(1)
                _reset_particle_spinboxes!(sp)
                _rebuild_particle_ui_cache!(app)
                _mark_custom_edited!(app)
            else
                focus_first_invalid!(ui)
            end
        end
        if ui_button!(
                ui, widget_id("tp_b_append"), "Append";
                variant = VARIANT_SECONDARY, invalid = !isempty(batch_err),
                min_w = 80.0f0, height = sm_h, weight = 1.0f0,
            )
            if isempty(batch_err)
                avail = MAX_PARTICLES - length(app.particles)
                if avail >= 2
                    gen = generate_particle_batch(
                        p, app.batch_param, min(Int(app.batch_count), avail),
                        app.batch_min, app.batch_max;
                        log_scale = app.batch_log,
                    )
                    append!(app.particles, gen)
                    _rebuild_particle_ui_cache!(app)
                    _mark_custom_edited!(app)
                end
            else
                focus_first_invalid!(ui)
            end
        end
        end_button_group!(ui)
        end_section!(ui)
    end

    p = app.particles[clamp(Int(app.selected_particle), 1, length(app.particles))]
    ui_separator!(ui; label = app.selected_particle_hdr)

    ui_label!(ui, "Species"; size_px = 12.0f0, color = th.text_muted)
    new_sp = ui_dropdown!(
        ui, widget_id("tp_c_species"), p.species_idx, CUSTOM_SPECIES_NAMES;
        width = 230.0f0, height = m.button_h,
    )
    if new_sp != p.species_idx
        p.species_idx = new_sp
        c.species_idx = new_sp
        _rebuild_particle_ui_cache!(app)
        _mark_custom_edited!(app)
    end

    if p.species_idx == Int32(4)
        nv, ok = _spin_row!(
            ui, "tp_c_q", "q", sp.q_c, p.q_c, -1.0e-15, 1.0e-15;
            step = 1.602e-19, units = "C", scientific = true,
        )
        ok && (p.q_c = nv; c.q_c = nv; _mark_custom_edited!(app))
        nv, ok = _spin_row!(
            ui, "tp_c_m", "m", sp.m_kg, p.m_kg, 1.0e-33, 1.0e-22;
            step = 1.0e-28, units = "kg", scientific = true,
        )
        ok && (p.m_kg = nv; c.m_kg = nv; _mark_custom_edited!(app))
    end

    nv, ok = _spin_row!(
        ui, "tp_c_x0", "x0", sp.x0, p.x0, -1.0e9, 1.0e9; step = 0.5, units = "m",
    )
    ok && (p.x0 = nv; c.x0 = nv; _mark_custom_edited!(app))
    nv, ok = _spin_row!(
        ui, "tp_c_y0", "y0", sp.y0, p.y0, -1.0e9, 1.0e9; step = 0.5, units = "m",
    )
    ok && (p.y0 = nv; c.y0 = nv; _mark_custom_edited!(app))
    nv, ok = _spin_row!(
        ui, "tp_c_z0", "z0", sp.z0, p.z0, -1.0e9, 1.0e9; step = 0.5, units = "m",
    )
    ok && (p.z0 = nv; c.z0 = nv; _mark_custom_edited!(app))

    new_ic = ui_segmented!(
        ui, widget_id("tp_c_icmode"), IC_MODE_NAMES, p.ic_mode; height = sm_h + 2.0f0,
    )
    if new_ic != p.ic_mode
        p.ic_mode = new_ic
        c.ic_mode = new_ic
        _mark_custom_edited!(app)
    end

    if p.ic_mode == Int32(IC_CARTESIAN)
        nv, ok = _spin_row!(
            ui, "tp_c_vx0", "vx0", sp.vx0, p.vx0, -3.0e8, 3.0e8;
            step = 0.5, units = "m/s", scientific = true,
        )
        ok && (p.vx0 = nv; c.vx0 = nv; _mark_custom_edited!(app))
        nv, ok = _spin_row!(
            ui, "tp_c_vy0", "vy0", sp.vy0, p.vy0, -3.0e8, 3.0e8;
            step = 0.5, units = "m/s", scientific = true,
        )
        ok && (p.vy0 = nv; c.vy0 = nv; _mark_custom_edited!(app))
        nv, ok = _spin_row!(
            ui, "tp_c_vz0", "vz0", sp.vz0, p.vz0, -3.0e8, 3.0e8;
            step = 0.5, units = "m/s", scientific = true,
        )
        ok && (p.vz0 = nv; c.vz0 = nv; _mark_custom_edited!(app))
    else
        nv, ok = _spin_row!(
            ui, "tp_c_ek", "Ek", sp.ek_ev, p.ek_ev, 1.0e-9, 1.0e9;
            step = 100.0, units = "eV", scientific = true,
        )
        ok && (p.ek_ev = nv; c.ek_ev = nv; _mark_custom_edited!(app))
        nv, ok = _spin_row!(
            ui, "tp_c_pitch", "Pitch", sp.pitch_deg, p.pitch_deg, 0.0, 180.0;
            step = 5.0, units = "°",
        )
        ok && (p.pitch_deg = nv; c.pitch_deg = nv; _mark_custom_edited!(app))
        nv, ok = _spin_row!(
            ui, "tp_c_azim", "Phase", sp.azim_deg, p.azim_deg, 0.0, 360.0;
            step = 15.0, units = "°",
        )
        ok && (p.azim_deg = nv; c.azim_deg = nv; _mark_custom_edited!(app))
    end

    bc_err = _boundary_validation_err(app.bc)
    begin_hstack!(ui; gap = 6.0f0, weight = 0.0f0)
    app.auto_run = ui_toggle!(
        ui, widget_id("tp_c_autorun"), "Auto", app.auto_run; height = 26.0f0,
    )
    run_clicked = ui_button!(
        ui, widget_id("tp_c_run"), "Run";
        variant = VARIANT_PRIMARY, icon = ICON_PLAY, invalid = !isempty(bc_err),
        min_w = 100.0f0, height = m.button_h, weight = 1.0f0,
    )
    if run_clicked
        if isempty(bc_err)
            app.dirty = true
        else
            focus_first_invalid!(ui)
        end
    end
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
        begin_field!(ui, "Box Limits")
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
        end_field!(ui; error = _boundary_validation_err(bc), message_width = 230.0f0)
    elseif bc.kind == Int32(BC_ABSORBING_SPHERE)
        rm, ok = _spin_row!(
            ui, "tp_b_rmax", "R max", sp.r_max, bc.r_max, 1.0e-6, 1.0e9; step = 0.5,
        )
        ok && (bc.r_max = rm; app.dirty = true)
    elseif bc.kind == Int32(BC_ABSORBING_SHELL)
        begin_field!(ui, "Shell Radii")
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
        end_field!(ui; error = _boundary_validation_err(bc), message_width = 230.0f0)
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
    changed = false
    if app.custom_synced_preset
        reset_custom_defaults!(app.custom)
        app.custom_synced_preset = false
        app.particles = ParticleSpec[particle_from_custom(app.custom)]
        app.selected_particle = Int32(1)
        changed = true
    end
    if bundle.has_grid_bounds && !app.custom_user_edited
        _center_custom_if_outside!(app.custom, bundle.grid_lo, bundle.grid_hi)
        if !isempty(app.particles)
            p1 = app.particles[1]
            p1.x0 = app.custom.x0
            p1.y0 = app.custom.y0
            p1.z0 = app.custom.z0
        end
        changed = true
    end
    if changed
        _reset_particle_spinboxes!(app.spins)
        _rebuild_particle_ui_cache!(app)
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
    _update_field_ui_cache!(app)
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
    _update_field_ui_cache!(app)
    if isempty(bundle.error_msg)
        _activate_custom_field!(app, bundle)
    else
        app.setup_mode = Int32(SETUP_CUSTOM)
        app.data.error_msg = bundle.error_msg
    end
    return nothing
end

function _save_and_load_sample_vtk!(app::AppState, raw_path::String)::Bool
    pstr = String(strip(raw_path))
    endswith(lowercase(pstr), ".vtk") || (pstr = pstr * ".vtk")
    try
        write_sample_field(pstr)
    catch err
        detail = if err isa Base.IOError
            err.msg
        elseif err isa SystemError
            err.prefix
        else
            "I/O error"
        end
        msg = "Failed to save sample VTK (" * detail * "): " * pstr
        app.status_msg = msg
        app.field_bundle = _error_field_bundle(Int32(FIELD_FILE), msg)
        app.field_source = Int32(FIELD_FILE)
        _update_field_ui_cache!(app)
        app.data.error_msg = msg
        return false
    end
    app.file_path_buf = TextBuffer(pstr; capacity = 1024)
    _apply_loaded_file!(app, pstr)
    return isempty(app.field_bundle.error_msg)
end

function _has_multi_particle_scope(app::AppState)::Bool
    return length(app.trajectories) > 1 ||
        (app.setup_mode == Int32(SETUP_CUSTOM) && length(app.particles) > 1)
end

function _export_trajectories_to_path!(
        app::AppState, raw_path::String; infer_format::Bool = false,
    )::Bool
    pstr = String(strip(raw_path))
    if isempty(pstr)
        app.export_status_str = "Export cancelled: empty path."
        app.export_status_is_err = true
        return false
    end
    ext = lowercase(splitext(pstr)[2])
    fmt = app.export_format
    if infer_format
        if ext == ".vtk"
            fmt = Int32(2)
        elseif ext == ".vtp"
            fmt = Int32(1)
        else
            pstr = pstr * (fmt == Int32(2) ? ".vtk" : ".vtp")
        end
    else
        want_ext = fmt == Int32(2) ? ".vtk" : ".vtp"
        if ext != want_ext
            pstr = if ext == ".vtp" || ext == ".vtk"
                splitext(pstr)[1] * want_ext
            else
                pstr * want_ext
            end
        end
    end

    subset = TrajectoryData[]
    pids = Int32[]
    tidxs = app.traj_particle_indices
    if app.export_scope == Int32(2) && _has_multi_particle_scope(app)
        sel_pos = 0
        @inbounds for k in eachindex(tidxs)
            if tidxs[k] == app.selected_particle && k <= length(app.trajectories)
                sel_pos = k
                break
            end
        end
        if sel_pos == 0
            app.export_status_str =
                "Selected particle #" *
                string(app.selected_particle) *
                " has no traced trajectory."
            app.export_status_is_err = true
            app.status_msg = app.export_status_str
            return false
        end
        push!(subset, app.trajectories[sel_pos])
        push!(pids, tidxs[sel_pos])
    elseif !isempty(app.trajectories)
        for i in eachindex(app.trajectories)
            push!(subset, app.trajectories[i])
            pid = i <= length(tidxs) ? tidxs[i] : Int32(i)
            push!(pids, pid)
        end
    elseif !isempty(app.data.xs)
        push!(subset, app.data)
        push!(pids, Int32(1))
    end

    has_pts = false
    for d in subset
        if !isempty(d.xs)
            has_pts = true
            break
        end
    end
    if !has_pts
        app.export_status_str = "No trajectory points to export."
        app.export_status_is_err = true
        app.status_msg = app.export_status_str
        return false
    end

    try
        if fmt == Int32(2)
            write_trajectory_vtk(
                pstr, subset; include_gc = app.export_include_gc, particle_ids = pids,
            )
        else
            write_trajectory_vtp(
                pstr, subset; include_gc = app.export_include_gc, particle_ids = pids,
            )
        end
    catch err
        detail::String = if err isa Base.IOError
            err.msg
        elseif err isa SystemError
            err.prefix
        elseif err isa ArgumentError
            msg = err.msg
            msg isa String ? msg : "Invalid argument"
        else
            "I/O error"
        end
        app.export_status_str = "Export failed (" * detail * "): " * basename(pstr)
        app.export_status_is_err = true
        app.status_msg = app.export_status_str
        return false
    end

    wrote_gc = app.export_include_gc && _has_exportable_gc(subset)
    fname = basename(pstr)
    if wrote_gc
        gcext = fmt == Int32(2) ? ".vtk" : ".vtp"
        gcname = basename(_gc_companion_path(pstr, gcext))
        app.export_status_str = "Exported " * fname * " + " * gcname
    else
        app.export_status_str = "Exported " * fname
    end
    app.export_status_is_err = false
    app.status_msg = app.export_status_str
    return true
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
            _update_field_ui_cache!(app)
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
            _update_field_ui_cache!(app)
            app.setup_mode == Int32(SETUP_CUSTOM) && (app.dirty = true)
        end
        ui_label!(
            ui, "Uses built-in scenario EM fields in Custom Setup.";
            size_px = 11.0f0, color = th.text_muted,
        )
    elseif app.field_source == Int32(FIELD_ANALYTICAL)
        ui_label!(ui, "Templates"; size_px = 12.0f0, color = th.text_muted)
        begin_responsive_grid!(
            ui; min_column_width = 108.0f0, max_columns = 2, gap = 6.0f0,
        )
        for k in 1:4
            if ui_button!(
                    ui, widget_id("tp_tpl_" * string(k)), ANALYTICAL_TEMPLATE_NAMES[k];
                    min_w = 90.0f0, height = 24.0f0, weight = 1.0f0,
                )
                code_buffer_set!(app.code_buf, ANALYTICAL_TEMPLATES[k])
            end
        end
        end_container!(ui)

        begin_field!(ui, "Field Equations")
        ui_code_editor!(
            ui, widget_id("tp_code_ed"), app.code_buf;
            syntax = SYNTAX_JULIA, show_line_numbers = true, font_size = 12.0f0,
            width = 240.0f0, height = 220.0f0,
        )
        end_field!(
            ui;
            hint = "Assign Bx/By/Bz & optional Ex/Ey/Ez (x, y, z, t)",
            error = app.field_bundle.error_msg,
            message_width = 230.0f0,
        )
        if ui_button!(
                ui, widget_id("tp_compile_run"), "Compile & Run";
                variant = VARIANT_PRIMARY, icon = ICON_PLAY,
                invalid = !isempty(app.field_bundle.error_msg),
                min_w = 148.0f0, height = 28.0f0,
            )
            _apply_analytical_code!(app)
            !isempty(app.field_bundle.error_msg) && focus_first_invalid!(ui)
        end
        if isempty(app.field_bundle.error_msg)
            ui_label!(
                ui, app.field_bundle.summary;
                size_px = 12.0f0, mono = true, color = th.success,
            )
        end
    else
        ui_text_wrapped!(
            ui, FORMAT_SUMMARY_STR;
            size_px = 11.0f0, color = th.text_muted, width = 230.0f0,
        )
        begin_field!(ui, "Field File")
        ui_text_input!(
            ui, widget_id("tp_fpath"), app.file_path_buf;
            placeholder = "Path to .vtk, .vti, .vtr, or .field...",
            width = 230.0f0, height = 28.0f0,
        )
        end_field!(
            ui;
            hint = "Supports .vtk, .vti, .vtr, or .field",
            error = app.field_bundle.error_msg,
            message_width = 230.0f0,
        )
        begin_button_group!(ui; gap = 0.0f0, weight = 0.0f0)
        if ui_button!(
                ui, widget_id("tp_browse"), "Browse...";
                variant = VARIANT_SECONDARY, icon = ICON_FOLDER,
                min_w = 96.0f0, height = 26.0f0, weight = 1.0f0,
            )
            app.file_dialog_purpose = Int32(1)
            open_file_dialog!(
                app.file_dialog;
                mode = FILE_DIALOG_OPEN,
                title = "Load EM Field (.vtk, .vti, .vtr, .field)",
                start_dir = _default_user_dir(),
            )
        end
        if ui_button!(
                ui, widget_id("tp_load_run"), "Load & Run";
                variant = VARIANT_PRIMARY, icon = ICON_PLAY,
                min_w = 104.0f0, height = 26.0f0, weight = 1.0f0,
            )
            _apply_loaded_file!(app, text_buffer_string(app.file_path_buf))
            !isempty(app.field_bundle.error_msg) && focus_first_invalid!(ui)
        end
        end_button_group!(ui)

        if ui_button!(
                ui, widget_id("tp_save_sample"), "Save Sample .vtk";
                variant = VARIANT_SECONDARY, icon = ICON_SAVE,
                min_w = 152.0f0, height = 26.0f0,
            )
            app.file_dialog_purpose = Int32(2)
            open_file_dialog!(
                app.file_dialog;
                mode = FILE_DIALOG_SAVE,
                title = "Save Sample EM Field (.vtk)",
                start_dir = _default_user_dir(),
                filter_ext = ".vtk",
                default_name = "sample_em_field.vtk",
            )
        end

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
            ub_id = widget_id("tp_use_bounds")
            if ui_button!(
                    ui, ub_id, "Use Grid Bounds";
                    variant = VARIANT_SECONDARY, icon = ICON_GRID,
                    min_w = 148.0f0, height = 26.0f0,
                )
                app.bc.kind = Int32(BC_ABSORBING_BOX)
                app.bc.lo = app.field_bundle.grid_lo
                app.bc.hi = app.field_bundle.grid_hi
                app.dirty = true
            end
            ui_tooltip!(
                ui, ub_id,
                "Set an Absorbing Box boundary matching the loaded grid extent",
            )
        end

        if isempty(app.field_bundle.error_msg)
            ui_label!(
                ui, app.field_bundle.summary;
                size_px = 12.0f0, mono = true, color = th.success,
            )
        end

        if app.field_bundle.has_grid_bounds && !isempty(app.grid_info_lines)
            begin_card!(
                ui;
                variant = VARIANT_OUTLINE, elevation = ELEV_NONE,
                padding = Edges(8.0f0), gap = 3.0f0,
            )
            ui_label!(ui, "Loaded Grid Info"; size_px = 11.0f0, bold = true)
            for line in app.grid_info_lines
                ui_label!(ui, line; size_px = 11.0f0, mono = true, color = th.text_muted)
            end
            end_card!(ui)
        end

        if begin_section!(
                ui, widget_id("tp_fmt_guide"), "Format Guide"; default_open = false,
            )
            for item in FORMAT_GUIDE_ITEMS
                ui_text_wrapped!(
                    ui, item; size_px = 11.0f0, color = th.text_muted, width = 220.0f0,
                )
            end
            end_section!(ui)
        end
    end
    return nothing
end

function _render_display_tab!(
        ui::UIContext, app::AppState, metrics::AppMetrics,
    )::Nothing
    th = ui.theme
    m = density_metrics(ui)
    ctrl_h = max(m.button_h, 26.0f0)

    app.params.show_full = ui_toggle!(
        ui, widget_id("tp_tog_full"), "Full Orbit", app.params.show_full; height = 24.0f0,
    )
    gc_id = widget_id("tp_tog_gc")
    new_gc = ui_toggle!(
        ui, gc_id, "Guiding Center", app.params.show_gc; height = 24.0f0,
    )
    ui_tooltip!(
        ui, gc_id,
        "Overlay guiding-center drift trajectory alongside full gyro-orbit",
    )
    if new_gc != app.params.show_gc
        app.params.show_gc = new_gc
        app.dirty = true
    end
    app.params.show_guides = ui_toggle!(
        ui, widget_id("tp_tog_guides"), "Field Guides", app.params.show_guides;
        height = 24.0f0,
    )

    if length(app.trajectories) > 1
        ui_label!(ui, "Orbit Coloring"; size_px = 11.0f0, color = th.text_muted)
        app.color_mode = ui_segmented!(
            ui, widget_id("tp_col_mode"), COLOR_MODE_NAMES, app.color_mode;
            height = 24.0f0,
        )
    end

    begin_button_group!(ui; gap = 0.0f0, weight = 0.0f0)
    play_lbl = app.playing ? "Pause" : "Play"
    play_icon = app.playing ? ICON_PAUSE : ICON_PLAY
    play_clicked = ui_button!(
        ui, widget_id("tp_play"), play_lbl;
        variant = VARIANT_PRIMARY, icon = play_icon,
        min_w = 78.0f0, height = ctrl_h, weight = 1.0f0,
    )
    if play_clicked
        app.playing = !app.playing
        if app.playing && app.play_frac >= 0.99f0
            app.play_frac = 0.02f0
        end
    end
    full_clicked = ui_button!(
        ui, widget_id("tp_full_btn"), "Full";
        variant = VARIANT_SECONDARY, icon = ICON_RESET,
        min_w = 68.0f0, height = ctrl_h, weight = 1.0f0,
    )
    if full_clicked
        app.playing = false
        app.play_frac = 1.0f0
    end
    end_button_group!(ui)

    new_frac = ui_slider!(
        ui, widget_id("tp_prog"), "Progress", app.play_frac, 0.02f0, 1.0f0;
        width = 230.0f0, height = 32.0f0,
    )
    if abs(new_frac - app.play_frac) > 1.0f-4
        app.play_frac = new_frac
    end

    ui_separator!(ui; label = "Appearance")
    ui_label!(ui, "Theme"; size_px = 11.0f0, color = th.text_muted)
    new_tp = ui_dropdown!(
        ui, widget_id("tp_theme_preset"), app.theme_preset, THEME_PRESET_NAMES;
        width = 230.0f0, height = ctrl_h,
    )
    if new_tp != app.theme_preset
        app.theme_preset = new_tp
        _sync_ui_theme_and_density!(ui, app)
        update_plot_views!(app)
        _rebuild_ensemble_table!(app)
        th = ui.theme
    end
    ui_label!(ui, "UI Density"; size_px = 11.0f0, color = th.text_muted)
    new_den = ui_dropdown!(
        ui, widget_id("tp_ui_density"), app.ui_density, DENSITY_NAMES;
        width = 230.0f0, height = ctrl_h,
    )
    if new_den != app.ui_density
        app.ui_density = new_den
        _sync_ui_theme_and_density!(ui, app)
    end

    ui_separator!(ui; label = "Export Trajectory")
    ui_label!(ui, "Format"; size_px = 11.0f0, color = th.text_muted)
    app.export_format = ui_segmented!(
        ui, widget_id("tp_exp_fmt"), EXPORT_FMT_NAMES, app.export_format;
        height = 24.0f0,
    )
    if _has_multi_particle_scope(app)
        ui_label!(ui, "Export Scope"; size_px = 11.0f0, color = th.text_muted)
        app.export_scope = ui_segmented!(
            ui, widget_id("tp_exp_scope"), PLOT_SCOPE_NAMES, app.export_scope;
            height = 24.0f0,
        )
    end
    app.export_include_gc = ui_checkbox!(
        ui, widget_id("tp_exp_gc"), "Include Guiding Center", app.export_include_gc;
        height = 22.0f0,
    )
    if ui_button!(
            ui, widget_id("tp_exp_btn"), "Export Trajectory...";
            variant = VARIANT_SECONDARY, icon = ICON_EXPORT,
            min_w = 158.0f0, height = ctrl_h,
        )
        app.file_dialog_purpose = Int32(3)
        is_legacy = app.export_format == Int32(2)
        open_file_dialog!(
            app.file_dialog;
            mode = FILE_DIALOG_SAVE,
            title = is_legacy ? "Export Trajectory (.vtk)" : "Export Trajectory (.vtp)",
            start_dir = _default_user_dir(),
            filter_ext = is_legacy ? ".vtk" : ".vtp",
            default_name = is_legacy ? "trajectory.vtk" : "trajectory.vtp",
        )
    end
    if !isempty(app.export_status_str)
        col = app.export_status_is_err ? th.danger : th.success
        ui_label!(
            ui, app.export_status_str;
            size_px = 11.0f0, mono = true, color = col,
        )
    end

    begin_card!(
        ui;
        variant = VARIANT_OUTLINE, elevation = ELEV_NONE,
        padding = Edges(8.0f0), gap = 4.0f0,
    )
    begin_hstack!(ui; gap = 6.0f0, align = ALIGN_CENTER, weight = 0.0f0)
    ui_label!(ui, "Diagnostics"; size_px = 12.0f0, bold = true)
    ui_spacer!(ui; weight = 1.0f0)
    fate_col = _fate_color(th, app.data.exit_fate)
    ui_badge!(
        ui, app.fate_badge_str;
        variant = VARIANT_SUBTLE, size = SIZE_XS, color = with_alpha(fate_col, 0x38),
        text_color = fate_col,
    )
    end_container!(ui)
    ui_metric!(ui, "Solve (ms)", Float32(app.data.solve_ms); size_px = 13.0f0)
    ui_metric!(
        ui, "Samples", Float32(length(app.data.ts)); is_int = true, size_px = 13.0f0,
    )
    ui_metric!(ui, "FPS", metrics.fps; size_px = 13.0f0)
    ui_metric!(ui, "RAM (MiB)", metrics.rss_mib; size_px = 13.0f0)
    ui_label!(ui, app.err_str; size_px = 12.0f0, mono = true, color = th.text_muted)
    ui_label!(ui, app.tgyro_str; size_px = 12.0f0, mono = true, color = th.text_muted)
    ui_label!(ui, app.dt_used_str; size_px = 12.0f0, mono = true, color = th.text_muted)
    ui_label!(ui, app.steps_str; size_px = 12.0f0, mono = true, color = th.text_muted)
    if !isempty(app.ensemble_str)
        ui_label!(
            ui, app.ensemble_str; size_px = 11.0f0, mono = true, color = th.text_muted,
        )
    end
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
    end_card!(ui)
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

    _sync_ui_theme_and_density!(ui, app)
    th = ui.theme
    m = density_metrics(ui)
    win_bp = ui_breakpoint(ui)

    viewport_id = widget_id("tp_viewport3d")
    plot_id = widget_id("tp_diag_plot")

    reset!(list)
    begin_frame!(ui, Rect(0.0f0, 0.0f0, w, h), dt)

    begin_vstack!(ui; gap = 8.0f0, padding = Edges(10.0f0), weight = 1.0f0)

    # Top header bar (reflows to two rows on narrow viewports)
    begin_reflow!(
        ui;
        stack_below = 840.0f0, gap = 8.0f0,
        padding = Edges(2.0f0, 6.0f0), align = ALIGN_CENTER, weight = 0.0f0,
    )
    begin_hstack!(ui; gap = 10.0f0, align = ALIGN_CENTER, weight = 1.0f0)
    ui_label!(ui, "TestParticle.jl"; size_px = 16.0f0, bold = true, color = th.accent)
    if win_bp >= BP_MEDIUM
        ui_label!(
            ui, "Interactive Charged Particle Explorer";
            size_px = 13.0f0, color = th.text_muted,
        )
    end
    end_container!(ui)
    begin_hstack!(ui; gap = 8.0f0, align = ALIGN_CENTER, weight = 0.0f0)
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
                app.particles = ParticleSpec[particle_from_custom(app.custom)]
                app.selected_particle = Int32(1)
                _reset_particle_spinboxes!(app.spins)
                _rebuild_particle_ui_cache!(app)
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
            _update_field_ui_cache!(app)
            if !app.solver_cfg.user_edited
                app.solver_cfg.steps_per_gyro = (
                        new_scen == Int32(SCENARIO_DIPOLE) ||
                        new_scen == Int32(SCENARIO_XLINE)
                    ) ? Int32(25) : Int32(40)
                _rebuild_solver_summary!(app)
            end
        end
        app.play_frac = 1.0f0
        app.playing = false
        app.dirty = true
    end
    is_light = _is_light_theme(app.theme_preset)
    theme_btn_id = widget_id("tp_theme")
    if ui_icon_button!(
            ui, theme_btn_id, is_light ? ICON_MOON : ICON_SUN;
            variant = VARIANT_SECONDARY, control_size = SIZE_SM, height = 30.0f0,
        )
        app.theme_preset = is_light ? THEME_DARK : THEME_LIGHT
        _sync_ui_theme_and_density!(ui, app)
        update_plot_views!(app)
        _rebuild_ensemble_table!(app)
        th = ui.theme
    end
    ui_tooltip!(
        ui, theme_btn_id, "Toggle Light / Dark theme (more presets in Display)",
    )
    reset_cam_id = widget_id("tp_reset_cam")
    reset_btn = ui_button!(
        ui, reset_cam_id, "Reset View";
        variant = VARIANT_SECONDARY, icon = ICON_RESET, min_w = 104.0f0, height = 30.0f0,
    )
    ui_tooltip!(ui, reset_cam_id, "Reset 3D camera orbit angle and zoom")
    if reset_btn
        cam_scen = app.setup_mode == Int32(SETUP_CUSTOM) ? Int32(0) : app.params.scenario
        reset_camera!(app.cam, cam_scen)
    end
    agent_lbl = if !app.mcp.active
        AGENT_BTN_OFF
    elseif app.mcp.request_count > 0
        AGENT_BTN_ACTIVE
    else
        AGENT_BTN_READY
    end
    agent_btn_id = widget_id("tp_agent_btn")
    if ui_button!(
            ui, agent_btn_id, agent_lbl;
            variant = app.mcp.active ? VARIANT_PRIMARY : VARIANT_SECONDARY,
            selected = app.mcp.active,
            icon = ICON_TERMINAL,
            min_w = 118.0f0, height = 30.0f0,
        )
        app.agent_modal_open = !app.agent_modal_open
    end
    ui_tooltip!(
        ui, agent_btn_id, "Configure local MCP server for AI agent integration",
    )
    end_container!(ui)
    end_container!(ui)

    # Main 2-pane split: sidebar (left) | 3D viewport + plot (right)
    begin_split!(
        ui, widget_id("tp_main_split");
        vertical = false, default_ratio = 0.28f0, min_px = 280.0f0, weight = 1.0f0,
    )

    begin_panel!(
        ui, "Controls"; padding = Edges(10.0f0), gap = m.spacing, weight = 1.0f0,
    )
    app.sidebar_tab = ui_tab_bar!(
        ui, widget_id("tp_sidebar_tab"), app.sidebar_tab, SIDEBAR_TABS; height = 30.0f0,
    )
    begin_scroll!(ui, widget_id("tp_side_scroll"); gap = m.spacing, weight = 1.0f0)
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
                    app.particles = ParticleSpec[particle_from_custom(app.custom)]
                    app.selected_particle = Int32(1)
                    _reset_particle_spinboxes!(app.spins)
                    _rebuild_particle_ui_cache!(app)
                    app.preset_field_idx = app.params.scenario
                    app.custom_synced_preset = true
                    app.custom_user_edited = false
                end
            else
                _rescale_active_bc!(app, 1.0, preset_unit)
                app.field_source = Int32(FIELD_PRESET)
                app.field_bundle = preset_field_bundle(app.params.scenario, app.params)
                _update_field_ui_cache!(app)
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
        _render_solver_tab!(ui, app)
    elseif app.sidebar_tab == Int32(3)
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
    begin_reflow!(
        ui;
        stack_below = 640.0f0, gap = 6.0f0, align = ALIGN_CENTER, weight = 0.0f0,
    )
    new_pmode = ui_segmented!(
        ui, widget_id("tp_plot_mode"), PLOT_MODE_NAMES, app.plot_mode;
        height = 26.0f0, weight = 1.0f0,
    )
    if new_pmode != app.plot_mode
        app.plot_mode = new_pmode
        if new_pmode == Int32(4)
            app.slice_dirty = true
        elseif new_pmode <= Int32(3)
            update_plot_views!(app)
        end
    end
    if app.plot_mode <= Int32(3)
        begin_hstack!(ui; gap = 6.0f0, align = ALIGN_CENTER, weight = 0.0f0)
        if length(app.trajectories) > 1
            new_ps = ui_segmented!(
                ui, widget_id("tp_plot_scope"), PLOT_SCOPE_NAMES, app.plot_scope;
                height = 26.0f0, weight = 1.0f0,
            )
            if new_ps != app.plot_scope
                app.plot_scope = new_ps
                update_plot_views!(app)
            end
        end
        plot_reset_clicked = ui_button!(
            ui, widget_id("tp_plot_reset"), "Reset Zoom"; min_w = 90.0f0, height = 26.0f0,
        )
        if plot_reset_clicked
            reset_plot_zoom!(app.plot_state)
        end
        end_container!(ui)
    end
    end_container!(ui)

    if app.plot_mode == Int32(4)
        begin_reflow!(
            ui;
            stack_below = 520.0f0, gap = 6.0f0, align = ALIGN_CENTER, weight = 0.0f0,
        )
        begin_hstack!(ui; gap = 6.0f0, align = ALIGN_CENTER, weight = 1.0f0)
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
        end_container!(ui)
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
    elseif app.plot_mode == Int32(5)
        prev_sel_row = app.ensemble_table.state.selected_row
        ev = ui_table!(
            ui, widget_id("tp_ens_table"), app.ensemble_table;
            height = 150.0f0, weight = 1.0f0,
        )
        if ev.action == ENSEMBLE_ACT_SELECT &&
                ev.row >= 1 && ev.row <= length(app.ensemble_row_pids)
            pid = app.ensemble_row_pids[ev.row]
            if pid > Int32(0) && app.setup_mode == Int32(SETUP_CUSTOM)
                _select_particle!(app, pid)
            end
        elseif ev.action == ENSEMBLE_ACT_ENABLE &&
                ev.row >= 1 && ev.row <= length(app.ensemble_row_pids)
            pid = app.ensemble_row_pids[ev.row]
            if pid >= Int32(1) && Int(pid) <= length(app.particles)
                app.particles[Int(pid)].enabled = true
                _mark_custom_edited!(app)
            end
        elseif app.setup_mode == Int32(SETUP_CUSTOM)
            sel_row = Int(app.ensemble_table.state.selected_row)
            if sel_row != Int(prev_sel_row) &&
                    sel_row >= 1 && sel_row <= length(app.ensemble_row_pids)
                pid = app.ensemble_row_pids[sel_row]
                if pid > Int32(0) && pid != app.selected_particle &&
                        Int(pid) <= length(app.particles) &&
                        app.particles[Int(pid)].enabled
                    _select_particle!(app, pid)
                end
            end
        end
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
        if app.file_dialog_purpose == Int32(2)
            app.file_dialog_purpose = Int32(1)
            _save_and_load_sample_vtk!(app, pstr)
        elseif app.file_dialog_purpose == Int32(3)
            app.file_dialog_purpose = Int32(1)
            _export_trajectories_to_path!(app, pstr)
        else
            app.file_dialog_purpose = Int32(1)
            app.file_path_buf = TextBuffer(pstr; capacity = 1024)
            _apply_loaded_file!(app, pstr)
        end
    end

    if app.plot_mode <= Int32(3) &&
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

    if app.agent_modal_open
        _render_agent_modal!(ui, app)
    end
    ui_toasts!(ui, app.toasts)

    end_base!(ui, list)
    vr, can_interact = begin_canvas!(ui, list, viewport_id)
    handle_viewport_input!(app.cam, ui, vr, can_interact)
    if !app.agent_modal_open && !app.file_dialog.is_open
        hud_lbl = if app.setup_mode == Int32(SETUP_CUSTOM)
            app.field_bundle.summary
        else
            ""
        end
        draw_viewport3d_ensemble!(
            list, ui, vr, app.cam, app.trajectories, app.traj_particle_indices,
            app.selected_particle, app.unified_bmin, app.unified_bmax,
            app.params, app.play_frac, _is_light_theme(app.theme_preset);
            hud_label = hud_lbl,
            is_custom = app.setup_mode == Int32(SETUP_CUSTOM),
            color_by_b = app.color_mode == Int32(2),
            legend_label = app.viewport_legend_str,
        )
    end
    end_canvas!(ui, list)
    end_overlays!(ui, list)
    return nothing
end

function _render_agent_modal!(ui::UIContext, app::AppState)::Nothing
    th = ui.theme
    srv = app.mcp
    dismiss = begin_modal!(
        ui, widget_id("tp_agent_modal"), "Connect AI Agent (MCP)";
        width = 510.0f0, height = 400.0f0,
    )
    ui_text_wrapped!(
        ui,
        "Connect Gemini CLI, Gemini Antigravity, or any MCP client to set up " *
            "simulations, inspect diagnostics, and export results in real time.";
        size_px = 12.0f0, color = th.text_muted, width = 470.0f0,
    )

    begin_hstack!(ui; gap = 8.0f0, align = ALIGN_CENTER, weight = 0.0f0)
    ui_led!(
        ui,
        srv.active ? "MCP BRIDGE ACTIVE" : "MCP BRIDGE OFF",
        srv.active ? STATUS_OK : STATUS_OFF;
        size = 12.0f0, mono = true,
    )
    ui_spacer!(ui; weight = 1.0f0)
    end_container!(ui)

    new_active = ui_toggle!(
        ui, widget_id("tp_mcp_enable"), "Enable Local Agent Bridge (MCP)", srv.active;
        height = 28.0f0,
    )
    if new_active != srv.active
        if new_active
            ok = mcp_server_start!(srv)
            if ok
                app.agent_auto_start_pref = true
                save_agent_prefs!(
                    srv.config_dir, true, srv.require_auth, MCP_DEFAULT_PORT,
                )
                push_toast!(
                    app.toasts, "Agent Bridge listening on 127.0.0.1:" * string(srv.port);
                    severity = TOAST_SUCCESS,
                )
            else
                push_toast!(
                    app.toasts,
                    isempty(srv.last_error) ? "Failed to start Agent Bridge" :
                        srv.last_error;
                    severity = TOAST_ERROR,
                )
            end
        else
            mcp_server_stop!(srv)
            app.agent_auto_start_pref = false
            save_agent_prefs!(srv.config_dir, false, srv.require_auth, MCP_DEFAULT_PORT)
            push_toast!(app.toasts, "Agent Bridge stopped"; severity = TOAST_INFO)
        end
    end

    ui_separator!(ui; label = "Connection Details")
    ui_label!(
        ui, srv.status_url_str;
        size_px = 12.0f0, mono = true,
        color = srv.active ? th.success : th.text_muted,
    )
    ui_label!(
        ui, srv.status_stats_str;
        size_px = 11.0f0, mono = true, color = th.text_muted,
    )
    if !isempty(srv.last_error)
        ui_label!(ui, srv.last_error; size_px = 11.0f0, mono = true, color = th.danger)
    end
    if !isempty(app.agent_last_action)
        ui_label!(
            ui, app.agent_last_action;
            size_px = 11.0f0, mono = true, color = th.text_muted,
        )
    end

    begin_hstack!(ui; gap = 8.0f0, weight = 0.0f0)
    new_auth = ui_toggle!(
        ui, widget_id("tp_mcp_auth"), "Require Bearer Token", srv.require_auth;
        height = 26.0f0, weight = 1.0f0,
    )
    if new_auth != srv.require_auth
        if new_auth && isempty(srv.token)
            tok = load_or_create_agent_token(srv.config_dir)
            if isempty(tok)
                push_toast!(
                    app.toasts,
                    "Failed to generate secure bearer token";
                    severity = TOAST_ERROR,
                )
            else
                srv.token = tok
                srv.require_auth = true
            end
        else
            srv.require_auth = new_auth
        end
        _update_mcp_status_strings!(srv)
        srv.active && _write_agent_discovery!(srv)
        save_agent_prefs!(
            srv.config_dir, app.agent_auto_start_pref, srv.require_auth, MCP_DEFAULT_PORT,
        )
    end
    if ui_button!(
            ui, widget_id("tp_mcp_regen"), "Regenerate Token";
            variant = VARIANT_SECONDARY, icon = ICON_REFRESH,
            min_w = 148.0f0, height = 26.0f0,
        )
        new_tok = mcp_regenerate_token!(srv)
        if isempty(new_tok)
            push_toast!(
                app.toasts, "Failed to generate secure bearer token";
                severity = TOAST_ERROR,
            )
        else
            push_toast!(app.toasts, "Agent bearer token regenerated"; severity = TOAST_INFO)
        end
    end
    end_container!(ui)

    ui_label!(
        ui, "Token: " * srv.token_preview_str;
        size_px = 11.0f0, mono = true, color = th.text_muted,
    )

    ui_separator!(ui; label = "Quick Setup (One-Click Copy)")
    begin_button_group!(ui; gap = 0.0f0, weight = 0.0f0)
    if ui_button!(
            ui, widget_id("tp_mcp_copy_cli"), "Copy Gemini CLI Cmd";
            variant = VARIANT_SECONDARY, icon = ICON_COPY,
            min_w = 152.0f0, height = 30.0f0, weight = 1.0f0,
        )
        input_set_clipboard!(ui.input, mcp_gemini_cli_command(srv))
        push_toast!(
            app.toasts, "Copied Gemini CLI command to clipboard";
            severity = TOAST_SUCCESS,
        )
    end
    if ui_button!(
            ui, widget_id("tp_mcp_copy_json"), "Copy Antigravity JSON";
            variant = VARIANT_SECONDARY, icon = ICON_COPY,
            min_w = 156.0f0, height = 30.0f0, weight = 1.0f0,
        )
        input_set_clipboard!(ui.input, mcp_json_snippet(srv))
        push_toast!(
            app.toasts, "Copied Antigravity MCP JSON to clipboard";
            severity = TOAST_SUCCESS,
        )
    end
    if ui_button!(
            ui, widget_id("tp_mcp_copy_url"), "Copy URL";
            variant = VARIANT_SECONDARY, icon = ICON_COPY,
            min_w = 96.0f0, height = 30.0f0,
        )
        input_set_clipboard!(ui.input, mcp_endpoint_url(srv))
        push_toast!(app.toasts, "Copied MCP URL to clipboard"; severity = TOAST_SUCCESS)
    end
    end_button_group!(ui)

    ui_text_wrapped!(
        ui,
        "Tip: Stdio MCP clients can also run `testparticle-gui --mcp-stdio` " *
            "to attach automatically whenever this window is open.";
        size_px = 11.0f0, color = th.text_muted, width = 470.0f0,
    )

    ui_spacer!(ui; weight = 1.0f0)
    begin_hstack!(ui; gap = 8.0f0, weight = 0.0f0)
    if !isempty(app.agent_undo_stack)
        if ui_button!(
                ui, widget_id("tp_mcp_undo"), "Undo Last Agent Edit";
                variant = VARIANT_SECONDARY, icon = ICON_UNDO,
                min_w = 166.0f0, height = 30.0f0,
            )
            undo_agent_edit!(app)
        end
    end
    ui_spacer!(ui; weight = 1.0f0)
    closed = ui_button!(
        ui, widget_id("tp_mcp_close"), "Close";
        variant = VARIANT_SECONDARY, icon = ICON_CLOSE,
        min_w = 92.0f0, height = 30.0f0,
    )
    end_container!(ui)
    end_modal!(ui)
    (dismiss || closed) && (app.agent_modal_open = false)
    return nothing
end

function _suppress_escape_quit!(inp::InputState, quit_all::Bool)::Nothing
    if inp.quit && !quit_all && !inp.close_requested && inp.last_key == KEY_ESCAPE
        inp.quit = false
    end
    return nothing
end

function _step_app!(
        app::AppState, _inp::InputState, dt::Float32, _w::Float32, _h::Float32,
    )::Nothing
    step_toasts!(app.toasts, dt)
    mcp_server_poll!(app.mcp, app)
    return nothing
end

function _apply_zoom_shortcut!(app::AppState, inp::InputState)::Bool
    (inp.key_mod & MOD_CTRL) == UInt16(0) && return false
    k = inp.last_key
    new_s = app.ui_scale
    if k == KEY_PLUS || k == Int32(43)
        new_s = clamp(app.ui_scale + 0.1f0, 0.75f0, 2.0f0)
    elseif k == KEY_MINUS
        new_s = clamp(app.ui_scale - 0.1f0, 0.75f0, 2.0f0)
    elseif k == KEY_0
        new_s = 1.0f0
    else
        return false
    end
    inp.last_key = Int32(0)
    if new_s != app.ui_scale
        app.ui_scale = new_s
        return true
    end
    return false
end

function _sync_ime_caret_rect!(ui::UIContext, last_caret::Base.RefValue{Rect})::Nothing
    r, focused = ui_caret_rect(ui)
    if focused && r != last_caret[]
        sdl_set_text_input_rect!(r)
        last_caret[] = r
    end
    return nothing
end

function _interactive_wait_ms(
        app::AppState, ui::UIContext, first_frame::Bool,
    )::Int32
    if first_frame || app.playing || app.dirty || ui_needs_redraw(ui)
        return Int32(0)
    end
    return app.mcp.active ? Int32(16) : Int32(50)
end

function _run_interactive_gui!(app::AppState, cfg::AppConfig)::Cint
    atlas = cfg.atlas === nothing ? _load_gui_atlas() : cfg.atlas
    wm = WindowManager(atlas; backend = cfg.backend, vsync = cfg.vsync)
    pidx = wm_open_window!(
        wm, cfg.title, cfg.width, cfg.height;
        tag = widget_id("app_main"), primary = true, drawlist_cap = cfg.drawlist_cap,
    )
    mw = wm.windows[pidx]
    metrics = AppMetrics()
    t_prev = time_ns()
    first_frame = true
    last_caret = Ref(Rect(0.0f0, 0.0f0, 0.0f0, 0.0f0))

    try
        while !wm.quit_all && mw.open && !mw.input.quit && !mw.input.close_requested
            wait_ms = _interactive_wait_ms(app, mw.ui, first_frame)
            wm_poll_events!(wm; timeout_ms = wait_ms)
            _suppress_escape_quit!(mw.input, wm.quit_all)
            (wm.quit_all || !mw.open || mw.input.quit || mw.input.close_requested) && break

            t_now = time_ns()
            dt = clamp(Float32((t_now - t_prev) * 1.0e-9), 0.0001f0, 0.1f0)
            t_prev = t_now
            metrics.dpi_scale = mw.dpi_scale
            _apply_zoom_shortcut!(app, mw.input)
            mw.ui.input = mw.input

            w = Float32(mw.width)
            h = Float32(mw.height)
            tr0 = time_ns()
            b = @allocated begin
                _step_app!(app, mw.input, dt, w, h)
                render_app!(mw.list, app, mw.ui, w, h, metrics)
            end
            wm_present_window!(wm, pidx, mw.ui.theme.bg)
            _sync_ime_caret_rect!(mw.ui, last_caret)
            metrics.alloc_bytes = Int32(min(b, Int(typemax(Int32))))
            metrics.render_ms = Float32((time_ns() - tr0) * 1.0e-6)
            metrics.fps = metrics.fps * 0.9f0 + (1.0f0 / dt) * 0.1f0
            metrics.frame_count += Int64(1)
            metrics.rss_acc += dt
            if metrics.rss_acc >= 0.5f0
                metrics.rss_mib = app_sample_rss_mib!(metrics.statm_buf)
                metrics.rss_acc = 0.0f0
            end
            first_frame = false
        end
    finally
        wm_destroy!(wm)
    end
    return Cint(0)
end

function _safe_load_sdf_font(
        fpath::String, mpath::String, fallback_path::String,
    )::SDFFontAtlas
    return try
        load_sdf_font(fpath; mono_path = mpath, fallback_path = fallback_path)
    catch
        empty_sdf_atlas()
    end
end

function _load_gui_atlas()::SDFFontAtlas
    for cand in (
            joinpath(dirname(Sys.BINDIR), "assets", "fonts", BAKED_ATLAS_FILENAME),
            joinpath(dirname(Sys.BINDIR), "Resources", "fonts", BAKED_ATLAS_FILENAME),
            joinpath(@__DIR__, "..", "assets", "fonts", BAKED_ATLAS_FILENAME),
        )
        if isfile(cand)
            baked = read_baked_atlas(cand)
            baked.loaded && return baked
        end
    end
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
    return _safe_load_sdf_font(fpath, mpath, _default_fallback_font_path())
end

function _render_app_to_png!(
        app::AppState,
        path::String;
        width::Int = 1280,
        height::Int = 800,
        atlas::SDFFontAtlas = _load_gui_atlas(),
        hide_overlays::Bool = false,
    )::Bool
    isempty(strip(path)) && return false
    parent = dirname(abspath(path))
    isdir(parent) || mkpath(parent)
    inp = InputState()
    ui = UIContext(atlas, inp)
    list = DrawList(65536)
    fb = Framebuffer(width, height)
    metrics = AppMetrics()
    metrics.fps = 60.0f0

    was_modal = app.agent_modal_open
    was_fd = app.file_dialog.is_open
    if hide_overlays
        app.agent_modal_open = false
        app.file_dialog.is_open = false
    end
    try
        for _ in 1:2
            render_app!(list, app, ui, Float32(width), Float32(height), metrics)
        end
    finally
        if hide_overlays
            app.agent_modal_open = was_modal
            app.file_dialog.is_open = was_fd
        end
    end

    clear!(fb, ui.theme.bg)
    execute!(fb, list, atlas)
    return export_png(path, fb)
end

function render_screenshot(
        path::String;
        scenario::Int32 = Int32(SCENARIO_DIPOLE),
        width::Int = 1280,
        height::Int = 800,
        theme_preset::Int32 = THEME_DARK,
        ui_density::Int32 = Int32(1),
        setup_mode::Int32 = Int32(SETUP_PRESET),
        sidebar_tab::Int32 = Int32(1),
        bc_kind::Int32 = Int32(BC_OPEN),
        field_source::Int32 = Int32(FIELD_PRESET),
        plot_mode::Int32 = Int32(1),
        file_path::String = "",
    )::Bool
    app = AppState(;
        scenario = scenario,
        theme_preset = theme_preset,
        ui_density = ui_density,
        setup_mode = setup_mode,
        sidebar_tab = sidebar_tab,
        bc_kind = bc_kind,
        field_source = field_source,
        plot_mode = plot_mode,
        file_path = file_path,
    )
    return _render_app_to_png!(app, path; width = width, height = height)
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

function _parse_theme_arg(name::String, default_val::Int32)::Int32
    k = lowercase(String(strip(name)))
    k == "dark" && return THEME_DARK
    k == "light" && return THEME_LIGHT
    k == "starship" && return THEME_STARSHIP
    (k == "high-contrast" || k == "high_contrast" || k == "highcontrast") &&
        return THEME_HIGH_CONTRAST
    return default_val
end

function _parse_density_arg(name::String, default_val::Int32)::Int32
    k = lowercase(String(strip(name)))
    k == "compact" && return Int32(1)
    k == "standard" && return Int32(2)
    k == "comfortable" && return Int32(3)
    return default_val
end

function _parse_cli_args(args::Vector{String})
    headless = false
    cpu = false
    frames = Int64(0)
    scenario = Int32(SCENARIO_DIPOLE)
    screenshot = ""
    theme_preset = THEME_DARK
    ui_density = Int32(1)
    export_path = ""
    mcp_enable = false
    mcp_port = -1
    mcp_no_auth = false
    mcp_stdio = false

    for arg in args
        if arg == "--headless"
            headless = true
        elseif arg == "--cpu"
            cpu = true
        elseif arg == "--light"
            theme_preset = THEME_LIGHT
        elseif startswith(arg, "--theme=")
            theme_preset = _parse_theme_arg(_substr_after(arg, 8), theme_preset)
        elseif startswith(arg, "--density=")
            ui_density = _parse_density_arg(_substr_after(arg, 10), ui_density)
        elseif arg == "--mcp"
            mcp_enable = true
        elseif arg == "--mcp-no-auth"
            mcp_no_auth = true
        elseif arg == "--mcp-stdio"
            mcp_stdio = true
        elseif startswith(arg, "--mcp-port=")
            v = _parse_cli_int64(arg, 12, Int64(-1))
            if v >= 0 && v <= 65535
                mcp_port = Int(v)
                mcp_enable = true
            end
        elseif startswith(arg, "--frames=")
            frames = _parse_cli_int64(arg, 10, frames)
        elseif startswith(arg, "--scenario=")
            v = _parse_cli_int64(arg, 12, Int64(scenario))
            scenario = Int32(clamp(v, Int64(1), Int64(4)))
        elseif startswith(arg, "--screenshot=")
            screenshot = _substr_after(arg, 13)
        elseif startswith(arg, "--export=")
            export_path = _substr_after(arg, 9)
        end
    end
    return (;
        headless, cpu, frames, scenario, screenshot, theme_preset, ui_density,
        export_path, mcp_enable, mcp_port, mcp_no_auth, mcp_stdio,
    )
end

function run_gui(; args::Vector{String} = ARGS)::Cint
    opts = _parse_cli_args(args)
    if opts.mcp_stdio
        return run_mcp_stdio(;
            scenario = opts.scenario, theme_preset = opts.theme_preset,
        )
    end
    if !isempty(opts.screenshot)
        ok = render_screenshot(
            opts.screenshot;
            scenario = opts.scenario,
            theme_preset = opts.theme_preset,
            ui_density = opts.ui_density,
        )
        if !isempty(opts.export_path)
            app_exp = AppState(;
                scenario = opts.scenario,
                theme_preset = opts.theme_preset,
                ui_density = opts.ui_density,
            )
            exp_ok = _export_trajectories_to_path!(
                app_exp, opts.export_path; infer_format = true,
            )
            ok = ok && exp_ok
        end
        return ok ? Cint(0) : Cint(1)
    end

    app = AppState(;
        scenario = opts.scenario,
        theme_preset = opts.theme_preset,
        ui_density = opts.ui_density,
    )
    if !isempty(opts.export_path)
        exp_ok = _export_trajectories_to_path!(app, opts.export_path; infer_format = true)
        if opts.headless
            exp_ok || return Cint(1)
            opts.frames == Int64(0) && return Cint(0)
        end
    end

    if !opts.headless
        auto_start, req_auth, saved_port = load_agent_prefs(app.mcp.config_dir)
        app.agent_auto_start_pref = auto_start
        app.mcp.require_auth = opts.mcp_no_auth ? false : req_auth
        _update_mcp_status_strings!(app.mcp)
        if opts.mcp_enable || auto_start
            use_port = opts.mcp_port >= 0 ? UInt16(opts.mcp_port) : saved_port
            mcp_server_start!(app.mcp; port = use_port)
        end
    end

    backend = opts.cpu ? BACKEND_CPU : BACKEND_GL
    frames = opts.headless && opts.frames == Int64(0) ? Int64(5) : opts.frames
    atlas = _load_gui_atlas()
    cfg = AppConfig(;
        title = "TestParticle.jl — Strata GUI",
        width = 1280,
        height = 800,
        backend = backend,
        headless = opts.headless,
        frames = frames,
        drawlist_cap = 65536,
        atlas = atlas,
    )
    return try
        if opts.headless
            run_app!(
                app, render_app!;
                config = cfg, step_fn = _step_app!, print_stats = false,
            )
        else
            _run_interactive_gui!(app, cfg)
        end
    finally
        mcp_server_stop!(app.mcp)
    end
end
