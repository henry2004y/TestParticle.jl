const PLOT_MODE_NAMES = String["Energy(t)", "|B|(t)", "X-Z Phase"]

mutable struct AppState
    params::SimParams
    data::TrajectoryData
    cam::Camera3D
    dirty::Bool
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
    run_simulation!(app.data, app.params)
    app.err_str = "|dE/E0|: " * _fmt_sci(app.data.rel_energy_err)
    app.tgyro_str = "T_gyro: " * _fmt_sci(app.data.t_gyro) * " s"
    app.time_cap_str = if app.data.time_capped
        "t capped: " * _fmt_sci(app.data.t_simulated) * " / " *
            string(round(app.data.t_requested; digits = 2)) * " s"
    else
        ""
    end
    update_plot_views!(app)
    app.dirty = false
    return nothing
end

function AppState(; scenario::Int32 = Int32(SCENARIO_DIPOLE), light_mode::Bool = false)
    params = SimParams(; scenario = scenario)
    data = TrajectoryData()
    cam = Camera3D()
    reset_camera!(cam, scenario)
    dom = PlotDomain(0.0, 1.0, 0.0, 1.0)
    pcfg = PlotConfig(; default_domain = dom)
    app = AppState(
        params,
        data,
        cam,
        true,
        light_mode,
        false,
        1.0f0,
        Int32(1),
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
        "Ready",
    )
    refresh_simulation!(app)
    return app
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
        ui, "Interactive Charged Particle Explorer"; size_px = 13.0f0, color = th.text_muted
    )
    ui_spacer!(ui; weight = 1.0f0)
    ui_label!(ui, "Scenario:"; size_px = 13.0f0)
    new_scen = ui_dropdown!(
        ui, widget_id("tp_scenario"), app.params.scenario, SCENARIO_NAMES;
        width = 225.0f0, height = 30.0f0,
    )
    if new_scen != app.params.scenario
        default_params!(app.params, new_scen)
        _sync_sliders_from_params!(app)
        reset_camera!(app.cam, new_scen)
        app.play_frac = 1.0f0
        app.playing = false
        app.dirty = true
    end
    new_light = ui_toggle!(
        ui, widget_id("tp_theme"), "Light", app.light_mode; height = 28.0f0
    )
    if new_light != app.light_mode
        app.light_mode = new_light
        update_plot_views!(app)
    end
    reset_btn = ui_button!(
        ui, widget_id("tp_reset_cam"), "Reset View"; min_w = 94.0f0, height = 30.0f0
    )
    if reset_btn
        reset_camera!(app.cam, app.params.scenario)
    end
    end_container!(ui)

    # Main 2-pane split: sidebar (left) | 3D viewport + plot (right)
    begin_split!(
        ui, widget_id("tp_main_split");
        vertical = false, default_ratio = 0.27f0, min_px = 260.0f0, weight = 1.0f0,
    )

    begin_panel!(
        ui, "Simulation Controls"; padding = Edges(10.0f0), gap = 6.0f0, weight = 1.0f0
    )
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
        width = 220.0f0, height = 34.0f0, is_int = specs[1].is_int,
    )
    if abs(ns1 - app.s1) > 1.0f-4
        app.s1 = ns1
        app.params.p1 = Float64(ns1)
        app.dirty = true
    end

    ns2 = ui_slider!(
        ui, widget_id("tp_s2"), specs[2].label, app.s2, specs[2].min_val, specs[2].max_val;
        width = 220.0f0, height = 34.0f0, is_int = specs[2].is_int,
    )
    if abs(ns2 - app.s2) > 1.0f-4
        app.s2 = ns2
        app.params.p2 = Float64(ns2)
        app.dirty = true
    end

    ns3 = ui_slider!(
        ui, widget_id("tp_s3"), specs[3].label, app.s3, specs[3].min_val, specs[3].max_val;
        width = 220.0f0, height = 34.0f0, is_int = specs[3].is_int,
    )
    if abs(ns3 - app.s3) > 1.0f-4
        app.s3 = ns3
        app.params.p3 = Float64(ns3)
        app.dirty = true
    end

    ns4 = ui_slider!(
        ui, widget_id("tp_s4"), specs[4].label, app.s4, specs[4].min_val, specs[4].max_val;
        width = 220.0f0, height = 34.0f0, is_int = specs[4].is_int,
    )
    if abs(ns4 - app.s4) > 1.0f-4
        app.s4 = ns4
        app.params.p4 = Float64(ns4)
        app.dirty = true
    end

    ui_separator!(ui; label = "Display & Playback")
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
        ui, widget_id("tp_play"), play_lbl; min_w = 72.0f0, height = 28.0f0, weight = 1.0f0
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
        width = 220.0f0, height = 32.0f0,
    )
    if abs(new_frac - app.play_frac) > 1.0f-4
        app.play_frac = new_frac
    end

    ui_separator!(ui; label = "Diagnostics")
    ui_metric!(ui, "Solve (ms)", Float32(app.data.solve_ms); size_px = 13.0f0)
    ui_metric!(ui, "Samples", Float32(length(app.data.ts)); is_int = true, size_px = 13.0f0)
    ui_metric!(ui, "FPS", metrics.fps; size_px = 13.0f0)
    ui_label!(ui, app.err_str; size_px = 12.0f0, mono = true, color = th.text_muted)
    ui_label!(ui, app.tgyro_str; size_px = 12.0f0, mono = true, color = th.text_muted)
    if !isempty(app.time_cap_str)
        ui_label!(
            ui, app.time_cap_str; size_px = 12.0f0, mono = true, color = th.warning
        )
    end
    end_container!(ui)

    split_second!(ui)

    begin_split!(
        ui, widget_id("tp_right_split");
        vertical = true, default_ratio = 0.65f0, min_px = 170.0f0, weight = 1.0f0,
    )

    ui_canvas!(ui, viewport_id; width = 480.0f0, height = 320.0f0, weight = 1.0f0)

    split_second!(ui)

    begin_panel!(
        ui, "Trajectory Telemetry"; padding = Edges(10.0f0), gap = 6.0f0, weight = 1.0f0
    )
    begin_hstack!(ui; gap = 8.0f0, weight = 0.0f0)
    new_pmode = ui_segmented!(
        ui, widget_id("tp_plot_mode"), PLOT_MODE_NAMES, app.plot_mode;
        height = 26.0f0, weight = 1.0f0,
    )
    if new_pmode != app.plot_mode
        app.plot_mode = new_pmode
        update_plot_views!(app)
    end
    plot_reset_clicked = ui_button!(
        ui, widget_id("tp_plot_reset"), "Reset Zoom"; min_w = 90.0f0, height = 26.0f0
    )
    if plot_reset_clicked
        reset_plot_zoom!(app.plot_state)
    end
    end_container!(ui)

    ui_plot!(
        ui, plot_id, app.plot_state, app.series_views, app.plot_config;
        width = 480.0f0, height = 150.0f0, weight = 1.0f0,
    )
    end_container!(ui)

    end_split!(ui)
    end_split!(ui)
    end_container!(ui)

    if begin_context_menu!(ui, widget_id("tp_plot_ctx"), plot_id; width = 160.0f0)
        if ui_menu_item!(ui, widget_id("tp_ctx_reset"), "Reset Zoom")
            reset_plot_zoom!(app.plot_state)
        end
        if ui_menu_item!(ui, widget_id("tp_ctx_csv"), "Export CSV")
            ok = export_plot_csv("testparticle_plot.csv", app.series_views)
            app.status_msg = ok ? "Exported testparticle_plot.csv" : "CSV export failed"
        end
        end_context_menu!(ui)
    end

    end_base!(ui, list)
    vr, can_interact = begin_canvas!(ui, list, viewport_id)
    handle_viewport_input!(app.cam, ui, vr, can_interact)
    draw_viewport3d!(
        list, ui, vr, app.cam, app.data, app.params, app.play_frac, app.light_mode
    )
    end_canvas!(ui, list)
    end_overlays!(ui, list)
    return nothing
end

function render_screenshot(
        path::String;
        scenario::Int32 = Int32(SCENARIO_DIPOLE),
        width::Int = 1280,
        height::Int = 800,
        light_mode::Bool = false,
    )::Bool
    fdir = joinpath(pkgdir(Strata), "assets", "fonts")
    font_path = joinpath(fdir, "DejaVuSans.ttf")
    mono_path = joinpath(fdir, "DejaVuSansMono.ttf")
    atlas = isfile(font_path) ?
        load_sdf_font(font_path; mono_path = isfile(mono_path) ? mono_path : "") :
        empty_sdf_atlas()

    inp = InputState()
    ui = UIContext(atlas, inp)
    list = DrawList(65536)
    fb = Framebuffer(width, height)
    app = AppState(; scenario = scenario, light_mode = light_mode)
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
            frames = parse(Int64, split(arg, "="; limit = 2)[2])
        elseif startswith(arg, "--scenario=")
            scenario = Int32(clamp(parse(Int, split(arg, "="; limit = 2)[2]), 1, 4))
        elseif startswith(arg, "--screenshot=")
            screenshot = String(split(arg, "="; limit = 2)[2])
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
