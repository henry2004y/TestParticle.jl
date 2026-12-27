# Typed AI Agent tools, SI-unit trajectory diagnostics, offscreen capture, and undo stack.

const MAX_AGENT_UNDO = 10

mutable struct _AgentAtlasCache
    loaded::Bool
    atlas::SDFFontAtlas
end

const _AGENT_ATLAS_CACHE = _AgentAtlasCache(false, empty_sdf_atlas())

function _get_agent_atlas()::SDFFontAtlas
    if !_AGENT_ATLAS_CACHE.loaded
        _AGENT_ATLAS_CACHE.atlas = _load_gui_atlas()
        _AGENT_ATLAS_CACHE.loaded = true
    end
    return _AGENT_ATLAS_CACHE.atlas
end

function capture_agent_snapshot(app::AppState, label::String)::AgentSnapshot
    parts = ParticleSpec[copy_particle(p) for p in app.particles]
    return AgentSnapshot(
        label,
        app.setup_mode,
        copy_sim_params(app.params),
        copy_custom_config(app.custom),
        app.custom_synced_preset,
        app.custom_user_edited,
        copy_solver_config(app.solver_cfg),
        copy_boundary(app.bc),
        parts,
        app.selected_particle,
        app.field_source,
        app.preset_field_idx,
        code_buffer_string(app.code_buf),
        text_buffer_string(app.file_path_buf),
        app.interp_order,
    )
end

function _push_agent_snapshot!(app::AppState, label::String)::Nothing
    snap = capture_agent_snapshot(app, label)
    push!(app.agent_undo_stack, snap)
    while length(app.agent_undo_stack) > MAX_AGENT_UNDO
        popfirst!(app.agent_undo_stack)
    end
    return nothing
end

function _restore_agent_snapshot!(app::AppState, snap::AgentSnapshot)::Nothing
    app.setup_mode = snap.setup_mode
    app.params = copy_sim_params(snap.params)
    app.custom = copy_custom_config(snap.custom)
    app.custom_synced_preset = snap.custom_synced_preset
    app.custom_user_edited = snap.custom_user_edited
    app.solver_cfg = copy_solver_config(snap.solver_cfg)
    app.bc = copy_boundary(snap.bc)
    app.particles = ParticleSpec[copy_particle(p) for p in snap.particles]
    app.selected_particle = snap.selected_particle
    app.field_source = snap.field_source
    app.preset_field_idx = snap.preset_field_idx
    code_buffer_set!(app.code_buf, snap.code_str)
    app.file_path_buf = TextBuffer(snap.file_path; capacity = 1024)
    app.interp_order = snap.interp_order

    if app.field_source == Int32(FIELD_ANALYTICAL)
        app.field_bundle = compile_analytical_fields(snap.code_str)
    elseif app.field_source == Int32(FIELD_FILE) && !isempty(strip(snap.file_path))
        ord = app.interp_order == Int32(2) ? 3 : 1
        app.field_bundle = load_field_file(snap.file_path; order = ord)
    else
        app.field_bundle = preset_field_bundle(app.preset_field_idx, app.params)
    end

    _sync_sliders_from_params!(app)
    _reset_all_spinboxes!(app.spins)
    _rebuild_solver_summary!(app)
    _rebuild_particle_ui_cache!(app)
    _update_field_ui_cache!(app)
    refresh_simulation!(app)
    app.plot_mode == Int32(4) && _refresh_slice!(app)
    return nothing
end

function undo_agent_edit!(app::AppState)::Tuple{Bool, String}
    if isempty(app.agent_undo_stack)
        return false, "Nothing to undo."
    end
    snap = pop!(app.agent_undo_stack)
    _restore_agent_snapshot!(app, snap)
    app.agent_last_action = "Undid: " * snap.label
    push_toast!(app.toasts, "Undid agent edit: " * snap.label; severity = TOAST_INFO)
    return true, snap.label
end

function render_app_to_png_file(
        app::AppState, path::String; width::Int = 800, height::Int = 500,
    )::Bool
    return _render_app_to_png!(
        app, path;
        width = width, height = height,
        atlas = _get_agent_atlas(), hide_overlays = true,
    )
end

function _exit_fate_slug(f::ExitFate)::String
    f == FATE_INNER_BOUNDARY && return "inner_boundary"
    f == FATE_OUTER_BOUNDARY && return "outer_boundary"
    f == FATE_OUTSIDE && return "outside"
    f == FATE_MAX_STEPS && return "max_steps"
    f == FATE_ENERGY_LOW && return "energy_low"
    f == FATE_ENERGY_HIGH && return "energy_high"
    return "active"
end

function _json_to_i64_checked(v::JsonVal)::Tuple{Bool, Int64}
    v.kind == J_NUM || return false, Int64(0)
    if v.is_int
        return true, v.i
    elseif isfinite(v.n) && v.n >= -9.0e18 && v.n <= 9.0e18
        return true, round(Int64, v.n)
    end
    return false, Int64(0)
end

function _match_named_choice(
        v::JsonVal, names::Vector{String}, default_idx::Int32 = Int32(0),
    )::Int32
    if v.kind == J_NUM
        ok_i, iv = _json_to_i64_checked(v)
        if ok_i && iv >= Int64(1) && iv <= Int64(length(names))
            return Int32(iv)
        end
        return default_idx
    elseif v.kind == J_STR
        key = lowercase(String(strip(v.s)))
        for i in eachindex(names)
            lowercase(names[i]) == key && return Int32(i)
        end
        for i in eachindex(names)
            occursin(key, lowercase(names[i])) && return Int32(i)
        end
    end
    return default_idx
end

function _active_field_model(app::AppState)::FieldModel
    if app.setup_mode == Int32(SETUP_CUSTOM)
        return app.field_bundle
    end
    return preset_field_bundle(app.params.scenario, app.params)
end

function _tool_text_result(msg::String; is_error::Bool = false)::Tuple{Bool, JsonVal}
    content = j_arr(JsonVal[j_obj("type" => j_str("text"), "text" => j_str(msg))])
    return is_error, content
end

function _tool_json_result(val::JsonVal; is_error::Bool = false)::Tuple{Bool, JsonVal}
    return _tool_text_result(json_string(val); is_error = is_error)
end

function _particle_to_json(p::ParticleSpec, idx::Int)::JsonVal
    sp_idx = clamp(Int(p.species_idx), 1, length(CUSTOM_SPECIES_NAMES))
    ic_idx = clamp(Int(p.ic_mode), 1, length(IC_MODE_NAMES))
    q_val, m_val = _resolve_particle_qm(p)
    return j_obj(
        "id" => j_int(idx),
        "enabled" => j_bool(p.enabled),
        "species" => j_str(CUSTOM_SPECIES_NAMES[sp_idx]),
        "q_c" => j_num(q_val),
        "m_kg" => j_num(m_val),
        "ic_mode" => j_str(IC_MODE_NAMES[ic_idx]),
        "position_m" => j_arr(JsonVal[j_num(p.x0), j_num(p.y0), j_num(p.z0)]),
        "velocity_m_s" => j_arr(JsonVal[j_num(p.vx0), j_num(p.vy0), j_num(p.vz0)]),
        "ek_ev" => j_num(p.ek_ev),
        "pitch_deg" => j_num(p.pitch_deg),
        "azim_deg" => j_num(p.azim_deg),
    )
end

function _boundary_to_json(bc::BoundaryConfig)::JsonVal
    b_idx = clamp(Int(bc.kind), 1, length(BOUNDARY_NAMES))
    return j_obj(
        "kind" => j_str(BOUNDARY_NAMES[b_idx]),
        "lo" => j_arr(JsonVal[j_num(bc.lo.x), j_num(bc.lo.y), j_num(bc.lo.z)]),
        "hi" => j_arr(JsonVal[j_num(bc.hi.x), j_num(bc.hi.y), j_num(bc.hi.z)]),
        "r_min" => j_num(bc.r_min),
        "r_max" => j_num(bc.r_max),
        "show_wireframe" => j_bool(bc.show_wireframe),
    )
end

function _solver_to_json(app::AppState)::JsonVal
    sc = app.solver_cfg
    p_idx = clamp(Int(app.params.solver), 1, length(SOLVER_NAMES))
    sm_idx = clamp(Int(sc.step_mode), 1, length(STEP_MODE_NAMES))
    fm_idx = clamp(Int(sc.fixed_dt_mode), 1, length(FIXED_DT_MODE_NAMES))
    return j_obj(
        "pusher" => j_str(SOLVER_NAMES[p_idx]),
        "relativistic_only" => j_bool(_is_relativistic_pusher(app.params.solver)),
        "step_mode" => j_str(STEP_MODE_NAMES[sm_idx]),
        "fixed_dt_mode" => j_str(FIXED_DT_MODE_NAMES[fm_idx]),
        "steps_per_gyro" => j_int(sc.steps_per_gyro),
        "manual_dt" => j_num(sc.manual_dt),
        "use_dt_bounds" => j_bool(sc.use_dt_bounds),
        "dt_min" => j_num(sc.dt_min),
        "dt_max" => j_num(sc.dt_max),
        "max_steps" => j_int(sc.max_steps),
        "stop_ek_min" => j_bool(sc.stop_ek_min),
        "ek_min_ev" => j_num(sc.ek_min_ev),
        "stop_ek_max" => j_bool(sc.stop_ek_max),
        "ek_max_ev" => j_num(sc.ek_max_ev),
        "summary" => j_str(app.solver_summary_str),
    )
end

function _state_summary_json(app::AppState)::JsonVal
    setup_idx = clamp(Int(app.setup_mode), 1, length(SETUP_MODE_NAMES))
    scen_idx = clamp(Int(app.params.scenario), 1, length(SCENARIO_NAMES))
    sp_idx = clamp(Int(app.params.species), 1, length(SPECIES_NAMES))
    fsrc_idx = clamp(Int(app.field_source), 1, length(FIELD_SOURCE_NAMES))
    pf_idx = clamp(Int(app.preset_field_idx), 1, length(SCENARIO_NAMES))
    pm_idx = clamp(Int(app.plot_mode), 1, length(PLOT_MODE_NAMES))
    ps_idx = clamp(Int(app.plot_scope), 1, length(PLOT_SCOPE_NAMES))
    sp_pl = clamp(Int(app.slice_plane), 1, length(SLICE_PLANE_NAMES))
    sp_qt = clamp(Int(app.slice_qty), 1, length(SLICE_QTY_NAMES))
    cm_idx = clamp(Int(app.color_mode), 1, length(COLOR_MODE_NAMES))
    tab_idx = clamp(Int(app.sidebar_tab), 1, length(SIDEBAR_TABS))
    ord_idx = clamp(Int(app.interp_order), 1, length(INTERP_ORDER_NAMES))

    specs = slider_specs(app.params.scenario)
    p_vals = (app.params.p1, app.params.p2, app.params.p3, app.params.p4)
    preset_sliders = JsonVal[]
    for k in 1:4
        push!(
            preset_sliders,
            j_obj(
                "index" => j_int(k),
                "label" => j_str(specs[k].label),
                "value" => j_num(p_vals[k]),
                "min" => j_num(specs[k].min_val),
                "max" => j_num(specs[k].max_val),
            ),
        )
    end

    parts_arr = JsonVal[_particle_to_json(app.particles[i], i) for i in eachindex(app.particles)]

    fm = _active_field_model(app)
    grid_obj = j_null()
    if fm.has_grid_bounds
        g = fm.grid
        grid_obj = j_obj(
            "dimensions" => j_arr(JsonVal[j_int(g.nx), j_int(g.ny), j_int(g.nz)]),
            "is_uniform" => j_bool(g.is_uniform),
            "has_e" => j_bool(g.has_e),
            "lo_m" => j_arr(JsonVal[j_num(g.lo.x), j_num(g.lo.y), j_num(g.lo.z)]),
            "hi_m" => j_arr(JsonVal[j_num(g.hi.x), j_num(g.hi.y), j_num(g.hi.z)]),
            "bmag_min_T" => j_num(g.b_min),
            "bmag_max_T" => j_num(g.b_max),
            "emag_min_V_m" => j_num(g.e_min),
            "emag_max_V_m" => j_num(g.e_max),
        )
    end

    field_obj = j_obj(
        "source" => j_str(FIELD_SOURCE_NAMES[fsrc_idx]),
        "preset_field" => j_str(SCENARIO_NAMES[pf_idx]),
        "summary" => j_str(fm.summary),
        "error" => j_str(fm.error_msg),
        "analytical_code" => j_str(code_buffer_string(app.code_buf)),
        "file_path" => j_str(text_buffer_string(app.file_path_buf)),
        "interp_order" => j_str(INTERP_ORDER_NAMES[ord_idx]),
        "grid_info" => grid_obj,
    )

    disp_obj = j_obj(
        "sidebar_tab" => j_str(SIDEBAR_TABS[tab_idx]),
        "plot_mode" => j_str(PLOT_MODE_NAMES[pm_idx]),
        "plot_scope" => j_str(PLOT_SCOPE_NAMES[ps_idx]),
        "slice_plane" => j_str(SLICE_PLANE_NAMES[sp_pl]),
        "slice_qty" => j_str(SLICE_QTY_NAMES[sp_qt]),
        "slice_frac" => j_num(app.slice_frac),
        "show_full" => j_bool(app.params.show_full),
        "show_gc" => j_bool(app.params.show_gc),
        "show_guides" => j_bool(app.params.show_guides),
        "color_mode" => j_str(COLOR_MODE_NAMES[cm_idx]),
        "theme" => j_str(
            THEME_PRESET_NAMES[clamp(Int(app.theme_preset), 1, length(THEME_PRESET_NAMES))],
        ),
        "density" => j_str(
            DENSITY_NAMES[clamp(Int(app.ui_density), 1, length(DENSITY_NAMES))],
        ),
        "play_frac" => j_num(app.play_frac),
        "camera" => j_obj(
            "az" => j_num(app.cam.az),
            "el" => j_num(app.cam.el),
            "zoom" => j_num(app.cam.zoom),
        ),
    )

    diag_obj = j_obj(
        "traced_count" => j_int(length(app.trajectories)),
        "selected_fate" => j_str(_exit_fate_slug(app.data.exit_fate)),
        "selected_steps" => j_int(app.data.steps_taken),
        "selected_t_simulated_s" => j_num(app.data.t_simulated),
        "selected_rel_energy_err" => app.data.has_energy_err ?
            j_num(app.data.rel_energy_err) : j_null(),
        "ensemble_summary" => j_str(app.ensemble_str),
        "error" => j_str(app.data.error_msg),
        "undo_depth" => j_int(length(app.agent_undo_stack)),
    )

    return j_obj(
        "setup_mode" => j_str(SETUP_MODE_NAMES[setup_idx]),
        "preset" => j_obj(
            "scenario" => j_str(SCENARIO_NAMES[scen_idx]),
            "species" => j_str(SPECIES_NAMES[sp_idx]),
            "sliders" => j_arr(preset_sliders),
        ),
        "custom" => j_obj(
            "relativistic" => j_bool(app.custom.relativistic),
            "effective_relativistic" => j_bool(
                app.custom.relativistic || _is_relativistic_pusher(app.params.solver),
            ),
            "t_end_s" => j_num(app.custom.t_end),
            "selected_particle" => j_int(app.selected_particle),
            "particles" => j_arr(parts_arr),
        ),
        "solver" => _solver_to_json(app),
        "boundary" => _boundary_to_json(app.bc),
        "field" => field_obj,
        "display" => disp_obj,
        "diagnostics" => diag_obj,
    )
end

function _ensure_custom_mode!(app::AppState)::Nothing
    if app.setup_mode != Int32(SETUP_CUSTOM)
        _rescale_active_bc!(app, _preset_unit_to_si(app.params.scenario), 1.0)
        if app.field_source == Int32(FIELD_PRESET)
            sync_custom_from_preset!(app.custom, app.params)
            app.particles = ParticleSpec[particle_from_custom(app.custom)]
            app.selected_particle = Int32(1)
            app.preset_field_idx = app.params.scenario
            app.field_bundle = preset_field_bundle(app.preset_field_idx, app.params)
        end
        app.setup_mode = Int32(SETUP_CUSTOM)
        reset_camera!(app.cam, Int32(0))
    end
    return nothing
end

function _notify_agent_mutation!(app::AppState, action::String)::Nothing
    app.agent_last_action = "Agent: " * action
    push_toast!(app.toasts, "Agent updated: " * action; severity = TOAST_INFO)
    return nothing
end

function _tool_get_state(app::AppState)::Tuple{Bool, JsonVal}
    app.dirty && refresh_simulation!(app)
    return _tool_json_result(_state_summary_json(app))
end

function _tool_set_preset(app::AppState, args::JsonVal)::Tuple{Bool, JsonVal}
    args.kind == J_OBJ || return _tool_text_result("Expected JSON object"; is_error = true)
    new_scen = app.params.scenario
    if j_has(args, "scenario")
        sc = _match_named_choice(j_get(args, "scenario"), SCENARIO_NAMES, Int32(0))
        sc == Int32(0) && return _tool_text_result(
            "Invalid scenario. Expected one of: Earth Dipole, ExB Drift, " *
                "Reconnection X-Line, Curvature Drift (or 1..4).";
            is_error = true,
        )
        new_scen = sc
    end

    new_params = copy_sim_params(app.params)
    if new_scen != app.params.scenario
        default_params!(new_params, new_scen)
    end
    if j_has(args, "species")
        sp = _match_named_choice(j_get(args, "species"), SPECIES_NAMES, Int32(0))
        sp == Int32(0) && return _tool_text_result(
            "Invalid species for preset mode (expected Proton or Electron).";
            is_error = true,
        )
        new_params.species = sp
    end

    specs = slider_specs(new_scen)
    if j_has(args, "p1")
        new_params.p1 = clamp(j_f64_field(args, "p1", new_params.p1), Float64(specs[1].min_val), Float64(specs[1].max_val))
    end
    if j_has(args, "p2")
        new_params.p2 = clamp(j_f64_field(args, "p2", new_params.p2), Float64(specs[2].min_val), Float64(specs[2].max_val))
    end
    if j_has(args, "p3")
        new_params.p3 = clamp(j_f64_field(args, "p3", new_params.p3), Float64(specs[3].min_val), Float64(specs[3].max_val))
    end
    if j_has(args, "p4")
        new_params.p4 = clamp(j_f64_field(args, "p4", new_params.p4), Float64(specs[4].min_val), Float64(specs[4].max_val))
    end

    # Readable aliases per preset scenario
    if new_scen == Int32(SCENARIO_DIPOLE)
        j_has(args, "ek_mev") && (new_params.p1 = clamp(j_f64_field(args, "ek_mev"), Float64(specs[1].min_val), Float64(specs[1].max_val)))
        j_has(args, "pitch_deg") && (new_params.p2 = clamp(j_f64_field(args, "pitch_deg"), Float64(specs[2].min_val), Float64(specs[2].max_val)))
        j_has(args, "l_shell") && (new_params.p3 = clamp(j_f64_field(args, "l_shell"), Float64(specs[3].min_val), Float64(specs[3].max_val)))
    elseif new_scen == Int32(SCENARIO_EXB)
        j_has(args, "ex_nv_m") && (new_params.p1 = clamp(j_f64_field(args, "ex_nv_m"), Float64(specs[1].min_val), Float64(specs[1].max_val)))
        j_has(args, "bz_nt") && (new_params.p2 = clamp(j_f64_field(args, "bz_nt"), Float64(specs[2].min_val), Float64(specs[2].max_val)))
        j_has(args, "vy0") && (new_params.p3 = clamp(j_f64_field(args, "vy0"), Float64(specs[3].min_val), Float64(specs[3].max_val)))
    elseif new_scen == Int32(SCENARIO_XLINE)
        j_has(args, "ek_kev") && (new_params.p1 = clamp(j_f64_field(args, "ek_kev"), Float64(specs[1].min_val), Float64(specs[1].max_val)))
        j_has(args, "ey_mv_m") && (new_params.p2 = clamp(j_f64_field(args, "ey_mv_m"), Float64(specs[2].min_val), Float64(specs[2].max_val)))
        j_has(args, "bn_nt") && (new_params.p3 = clamp(j_f64_field(args, "bn_nt"), Float64(specs[3].min_val), Float64(specs[3].max_val)))
    else
        j_has(args, "b0_nt") && (new_params.p1 = clamp(j_f64_field(args, "b0_nt"), Float64(specs[1].min_val), Float64(specs[1].max_val)))
        j_has(args, "vy0") && (new_params.p2 = clamp(j_f64_field(args, "vy0"), Float64(specs[2].min_val), Float64(specs[2].max_val)))
        j_has(args, "vz0") && (new_params.p3 = clamp(j_f64_field(args, "vz0"), Float64(specs[3].min_val), Float64(specs[3].max_val)))
    end
    j_has(args, "t_end") && (new_params.p4 = clamp(j_f64_field(args, "t_end"), Float64(specs[4].min_val), Float64(specs[4].max_val)))

    _push_agent_snapshot!(app, "set_preset")
    old_unit = app.setup_mode == Int32(SETUP_CUSTOM) ?
        1.0 : _preset_unit_to_si(app.params.scenario)
    new_unit = _preset_unit_to_si(new_scen)
    scen_changed = new_scen != app.params.scenario || app.setup_mode != Int32(SETUP_PRESET)

    if new_scen != app.params.scenario
        reset_camera!(app.cam, new_scen)
        if !app.solver_cfg.user_edited
            app.solver_cfg.steps_per_gyro = (
                    new_scen == Int32(SCENARIO_DIPOLE) ||
                    new_scen == Int32(SCENARIO_XLINE)
                ) ? Int32(25) : Int32(40)
            _rebuild_solver_summary!(app)
        end
    elseif app.setup_mode != Int32(SETUP_PRESET)
        reset_camera!(app.cam, new_scen)
    end
    _rescale_active_bc!(app, old_unit, new_unit)
    app.params = new_params
    app.setup_mode = Int32(SETUP_PRESET)
    app.field_source = Int32(FIELD_PRESET)
    app.preset_field_idx = new_scen

    _sync_sliders_from_params!(app)
    app.field_bundle = preset_field_bundle(new_scen, app.params)
    _update_field_ui_cache!(app)
    app.play_frac = 1.0f0
    app.playing = false
    scen_changed && _reset_all_spinboxes!(app.spins)
    refresh_simulation!(app)
    app.plot_mode == Int32(4) && _refresh_slice!(app)
    _notify_agent_mutation!(app, "set_preset (" * SCENARIO_NAMES[Int(new_scen)] * ")")
    return _tool_json_result(_state_summary_json(app))
end

function _tool_set_field(app::AppState, args::JsonVal)::Tuple{Bool, JsonVal}
    args.kind == J_OBJ || return _tool_text_result("Expected JSON object"; is_error = true)
    src_str = lowercase(String(strip(j_str_field(args, "source", ""))))
    if isempty(src_str)
        if j_has(args, "code") || j_has(args, "template")
            src_str = "analytical"
        elseif j_has(args, "path")
            src_str = "file"
        elseif j_has(args, "scenario")
            src_str = "preset"
        else
            return _tool_text_result(
                "Missing 'source' (preset, analytical, or file)."; is_error = true,
            )
        end
    end

    if src_str == "preset"
        pf = j_has(args, "scenario") ?
            _match_named_choice(j_get(args, "scenario"), SCENARIO_NAMES, Int32(0)) :
            app.preset_field_idx
        pf == Int32(0) && return _tool_text_result(
            "Invalid preset field scenario."; is_error = true,
        )
        _push_agent_snapshot!(app, "set_field (preset)")
        _ensure_custom_mode!(app)
        app.field_source = Int32(FIELD_PRESET)
        app.preset_field_idx = pf
        app.field_bundle = preset_field_bundle(pf, app.params)
        _update_field_ui_cache!(app)
        refresh_simulation!(app)
        app.plot_mode == Int32(4) && _refresh_slice!(app)
        _notify_agent_mutation!(app, "set_field (Preset)")
        return _tool_json_result(_state_summary_json(app))
    elseif src_str == "analytical"
        code = if j_has(args, "template")
            tid = clamp(Int(j_i64_field(args, "template", Int64(1))), 1, length(ANALYTICAL_TEMPLATES))
            ANALYTICAL_TEMPLATES[tid]
        else
            j_str_field(args, "code", "")
        end
        isempty(strip(code)) && return _tool_text_result(
            "Analytical field requires non-empty 'code' (assigning Bx/By/Bz).";
            is_error = true,
        )
        bundle = compile_analytical_fields(code)
        if !isempty(bundle.error_msg)
            return _tool_text_result(
                "Analytical field error: " * bundle.error_msg; is_error = true,
            )
        end
        _push_agent_snapshot!(app, "set_field (analytical)")
        code_buffer_set!(app.code_buf, code)
        app.field_bundle = bundle
        app.field_source = Int32(FIELD_ANALYTICAL)
        _update_field_ui_cache!(app)
        _activate_custom_field!(app, bundle)
        refresh_simulation!(app)
        app.plot_mode == Int32(4) && _refresh_slice!(app)
        _notify_agent_mutation!(app, "set_field (Analytical)")
        return _tool_json_result(_state_summary_json(app))
    elseif src_str == "file"
        fpath = String(strip(j_str_field(args, "path", "")))
        isempty(fpath) && return _tool_text_result(
            "File field requires 'path' to .vtk, .vti, .vtr, or .field.";
            is_error = true,
        )
        new_order = app.interp_order
        if j_has(args, "interp_order")
            ov = j_get(args, "interp_order")
            if ov.kind == J_NUM
                ok_i, iv = _json_to_i64_checked(ov)
                ok_i && (new_order = iv >= Int64(2) ? Int32(2) : Int32(1))
            elseif ov.kind == J_STR
                new_order = lowercase(strip(ov.s)) == "cubic" ? Int32(2) : Int32(1)
            end
        end
        ord = new_order == Int32(2) ? 3 : 1
        bundle = load_field_file(fpath; order = ord)
        if !isempty(bundle.error_msg)
            return _tool_text_result(
                "Field file error: " * bundle.error_msg; is_error = true,
            )
        end
        _push_agent_snapshot!(app, "set_field (file)")
        app.interp_order = new_order
        app.file_path_buf = TextBuffer(fpath; capacity = 1024)
        app.field_bundle = bundle
        app.field_source = Int32(FIELD_FILE)
        _update_field_ui_cache!(app)
        _activate_custom_field!(app, bundle)
        if j_bool_field(args, "use_grid_bounds", false) && bundle.has_grid_bounds
            app.bc.kind = Int32(BC_ABSORBING_BOX)
            app.bc.lo = bundle.grid_lo
            app.bc.hi = bundle.grid_hi
            _reset_all_spinboxes!(app.spins)
        end
        refresh_simulation!(app)
        app.plot_mode == Int32(4) && _refresh_slice!(app)
        _notify_agent_mutation!(app, "set_field (" * basename(fpath) * ")")
        return _tool_json_result(_state_summary_json(app))
    end
    return _tool_text_result(
        "Unknown field source '$src_str' (expected preset, analytical, or file).";
        is_error = true,
    )
end

function _parse_particle_obj(obj::JsonVal, base::ParticleSpec)::Tuple{Bool, String, ParticleSpec}
    obj.kind == J_OBJ || return false, "Particle entry must be a JSON object.", base
    p = copy_particle(base)
    j_has(obj, "enabled") && (p.enabled = j_bool_field(obj, "enabled", p.enabled))
    if j_has(obj, "species")
        sp = _match_named_choice(j_get(obj, "species"), CUSTOM_SPECIES_NAMES, Int32(0))
        sp == Int32(0) && return false, "Invalid particle species.", p
        p.species_idx = sp
        if sp != Int32(4)
            p.q_c, p.m_kg = _resolve_particle_qm(p)
        end
    end
    j_has(obj, "q_c") && (p.q_c = j_f64_field(obj, "q_c", p.q_c))
    j_has(obj, "m_kg") && (p.m_kg = j_f64_field(obj, "m_kg", p.m_kg))
    if p.species_idx == Int32(4) && p.m_kg <= 0.0
        return false, "Custom species mass 'm_kg' must be positive.", p
    end
    if j_has(obj, "ic_mode")
        icm = _match_named_choice(j_get(obj, "ic_mode"), IC_MODE_NAMES, Int32(0))
        icm == Int32(0) && return false, "Invalid ic_mode (Cartesian or Pitch/Energy).", p
        p.ic_mode = icm
    end
    if j_has(obj, "position")
        okp, pos = j_vec3_field(obj, "position", Vec3(p.x0, p.y0, p.z0))
        okp || return false, "'position' must be [x, y, z].", p
        p.x0 = pos.x; p.y0 = pos.y; p.z0 = pos.z
    end
    j_has(obj, "x0") && (p.x0 = j_f64_field(obj, "x0", p.x0))
    j_has(obj, "y0") && (p.y0 = j_f64_field(obj, "y0", p.y0))
    j_has(obj, "z0") && (p.z0 = j_f64_field(obj, "z0", p.z0))
    if j_has(obj, "velocity")
        okv, vel = j_vec3_field(obj, "velocity", Vec3(p.vx0, p.vy0, p.vz0))
        okv || return false, "'velocity' must be [vx, vy, vz].", p
        p.vx0 = vel.x; p.vy0 = vel.y; p.vz0 = vel.z
        j_has(obj, "ic_mode") || (p.ic_mode = Int32(IC_CARTESIAN))
    end
    j_has(obj, "vx0") && (p.vx0 = j_f64_field(obj, "vx0", p.vx0))
    j_has(obj, "vy0") && (p.vy0 = j_f64_field(obj, "vy0", p.vy0))
    j_has(obj, "vz0") && (p.vz0 = j_f64_field(obj, "vz0", p.vz0))
    if j_has(obj, "ek_ev") || j_has(obj, "pitch_deg") || j_has(obj, "azim_deg")
        j_has(obj, "ek_ev") && (p.ek_ev = max(j_f64_field(obj, "ek_ev", p.ek_ev), 1.0e-12))
        j_has(obj, "pitch_deg") && (p.pitch_deg = clamp(j_f64_field(obj, "pitch_deg", p.pitch_deg), 0.0, 180.0))
        j_has(obj, "azim_deg") && (p.azim_deg = mod(j_f64_field(obj, "azim_deg", p.azim_deg), 360.0))
        j_has(obj, "ic_mode") || (p.ic_mode = Int32(IC_PITCH_ENERGY))
    end
    return true, "", p
end

function _match_pusher_choice(v::JsonVal)::Int32
    v.kind == J_NUM && return _match_named_choice(v, SOLVER_NAMES, Int32(0))
    if v.kind == J_STR
        key = lowercase(String(strip(v.s)))
        isempty(key) && return Int32(0)
        norm = replace(key, ' ' => "", '-' => "", '_' => "")
        norm == "boris" && return Int32(SOLVER_BORIS)
        (norm == "mb4" || norm == "multistepboris4") && return Int32(SOLVER_MB4)
        (norm == "mb6" || norm == "multistepboris6") && return Int32(SOLVER_MB6)
        norm == "vay" && return Int32(SOLVER_VAY)
        (norm == "higueracary" || norm == "hc") && return Int32(SOLVER_HIGUERA_CARY)
        return _match_named_choice(v, SOLVER_NAMES, Int32(0))
    end
    return Int32(0)
end

function _match_batch_param(v::JsonVal)::Int32
    if v.kind == J_NUM
        ok_i, iv = _json_to_i64_checked(v)
        (ok_i && iv >= Int64(1) && iv <= Int64(6)) && return Int32(iv)
        return Int32(0)
    elseif v.kind == J_STR
        s = lowercase(String(strip(v.s)))
        (s == "pitch" || s == "pitch_deg" || startswith(s, "pitch")) && return Int32(BATCH_PITCH)
        (s == "energy" || s == "ek" || s == "ek_ev" || startswith(s, "energy")) && return Int32(BATCH_ENERGY)
        (s == "phase" || s == "azim" || s == "azim_deg" || startswith(s, "phase")) && return Int32(BATCH_PHASE)
        (s == "x" || s == "x0" || startswith(s, "x ")) && return Int32(BATCH_X)
        (s == "y" || s == "y0" || startswith(s, "y ")) && return Int32(BATCH_Y)
        (s == "z" || s == "z0" || startswith(s, "z ")) && return Int32(BATCH_Z)
    end
    return Int32(0)
end

function _tool_set_particles(app::AppState, args::JsonVal)::Tuple{Bool, JsonVal}
    args.kind == J_OBJ || return _tool_text_result("Expected JSON object"; is_error = true)

    from_preset_sync = app.setup_mode != Int32(SETUP_CUSTOM) &&
        app.field_source == Int32(FIELD_PRESET)
    new_custom = copy_custom_config(app.custom)
    from_preset_sync && sync_custom_from_preset!(new_custom, app.params)

    if j_has(args, "relativistic")
        new_custom.relativistic = j_bool_field(args, "relativistic", new_custom.relativistic)
    end
    if j_has(args, "t_end")
        new_custom.t_end = max(j_f64_field(args, "t_end", new_custom.t_end), 1.0e-9)
    end

    has_new_parts = false
    has_batch = false
    new_parts = ParticleSpec[]
    new_bp = app.batch_param
    new_cnt = Int(app.batch_count)
    new_vmin = app.batch_min
    new_vmax = app.batch_max
    new_log = app.batch_log

    if j_has(args, "particles")
        pv = j_get(args, "particles")
        if pv.kind != J_ARR || isempty(pv.arr) || length(pv.arr) > MAX_PARTICLES
            return _tool_text_result(
                "'particles' must be a non-empty array of at most 32 objects.";
                is_error = true,
            )
        end
        base = if from_preset_sync
            particle_from_custom(new_custom)
        elseif isempty(app.particles)
            ParticleSpec()
        else
            app.particles[1]
        end
        for item in pv.arr
            okp, errp, spec = _parse_particle_obj(item, base)
            okp || return _tool_text_result(errp; is_error = true)
            push!(new_parts, spec)
        end
        has_new_parts = true
    elseif j_has(args, "batch")
        bv = j_get(args, "batch")
        bv.kind == J_OBJ || return _tool_text_result("'batch' must be an object."; is_error = true)
        bp = _match_batch_param(j_get(bv, "param"))
        bp == Int32(0) && return _tool_text_result(
            "Invalid batch 'param' (expected pitch, energy, phase, x, y, or z).";
            is_error = true,
        )
        cnt = clamp(Int(j_i64_field(bv, "count", Int64(5))), 2, MAX_PARTICLES)
        vmin = j_f64_field(bv, "min", 15.0)
        vmax = j_f64_field(bv, "max", 85.0)
        log_sc = j_bool_field(bv, "log_scale", false)
        base = if j_has(bv, "base")
            okb, errb, spec = _parse_particle_obj(j_get(bv, "base"), ParticleSpec())
            okb || return _tool_text_result(errb; is_error = true)
            spec
        elseif from_preset_sync
            particle_from_custom(new_custom)
        elseif !isempty(app.particles)
            sel = clamp(Int(app.selected_particle), 1, length(app.particles))
            app.particles[sel]
        else
            ParticleSpec()
        end
        new_bp = bp
        new_cnt = cnt
        new_vmin = vmin
        new_vmax = vmax
        new_log = log_sc
        new_parts = generate_particle_batch(base, bp, cnt, vmin, vmax; log_scale = log_sc)
        has_batch = true
    end

    target_len = (has_new_parts || has_batch) ? length(new_parts) :
        (from_preset_sync || isempty(app.particles) ? 1 : length(app.particles))
    new_sel = (has_new_parts || has_batch) ? Int32(1) : app.selected_particle
    if j_has(args, "selected_particle")
        sel = clamp(Int(j_i64_field(args, "selected_particle", Int64(1))), 1, target_len)
        new_sel = Int32(sel)
    end

    saved_bp = app.batch_param
    saved_bcnt = app.batch_count
    saved_bmin = app.batch_min
    saved_bmax = app.batch_max
    saved_blog = app.batch_log

    _push_agent_snapshot!(app, "set_particles")
    _ensure_custom_mode!(app)
    app.custom = new_custom
    if has_new_parts
        app.particles = new_parts
    elseif has_batch
        app.batch_param = new_bp
        app.batch_count = Int32(new_cnt)
        app.batch_min = new_vmin
        app.batch_max = new_vmax
        app.batch_log = new_log
        app.particles = new_parts
    end
    app.selected_particle = clamp(new_sel, Int32(1), Int32(length(app.particles)))
    app.custom_synced_preset = false
    app.custom_user_edited = true
    _reset_all_spinboxes!(app.spins)
    _rebuild_particle_ui_cache!(app)
    refresh_simulation!(app)
    app.plot_mode == Int32(4) && _refresh_slice!(app)
    if !isempty(app.data.error_msg)
        sim_err = app.data.error_msg
        if has_batch
            app.batch_param = saved_bp
            app.batch_count = saved_bcnt
            app.batch_min = saved_bmin
            app.batch_max = saved_bmax
            app.batch_log = saved_blog
        end
        isempty(app.agent_undo_stack) || _restore_agent_snapshot!(app, pop!(app.agent_undo_stack))
        return _tool_text_result("Simulation error: " * sim_err; is_error = true)
    end
    _notify_agent_mutation!(app, "set_particles (" * string(length(app.particles)) * ")")
    return _tool_json_result(_state_summary_json(app))
end

function _tool_set_solver(app::AppState, args::JsonVal)::Tuple{Bool, JsonVal}
    args.kind == J_OBJ || return _tool_text_result("Expected JSON object"; is_error = true)

    new_pusher = app.params.solver
    if j_has(args, "pusher")
        sv = _match_pusher_choice(j_get(args, "pusher"))
        sv == Int32(0) && return _tool_text_result(
            "Invalid pusher (expected Boris, MB4, MB6, Vay, or HigueraCary).";
            is_error = true,
        )
        new_pusher = sv
    end

    sc = copy_solver_config(app.solver_cfg)
    if j_has(args, "step_mode")
        sm = _match_named_choice(j_get(args, "step_mode"), STEP_MODE_NAMES, Int32(0))
        sm == Int32(0) && return _tool_text_result(
            "Invalid step_mode (expected Fixed or Adaptive)."; is_error = true,
        )
        sc.step_mode = sm
    end
    if j_has(args, "fixed_dt_mode")
        fm = _match_named_choice(j_get(args, "fixed_dt_mode"), FIXED_DT_MODE_NAMES, Int32(0))
        fm == Int32(0) && return _tool_text_result(
            "Invalid fixed_dt_mode (expected Steps/gyro or Manual dt)."; is_error = true,
        )
        sc.fixed_dt_mode = fm
    end
    if j_has(args, "steps_per_gyro")
        sc.steps_per_gyro = Int32(clamp(j_i64_field(args, "steps_per_gyro", Int64(sc.steps_per_gyro)), 4, 2000))
    end
    if j_has(args, "manual_dt")
        sc.manual_dt = max(j_f64_field(args, "manual_dt", sc.manual_dt), 1.0e-15)
        j_has(args, "fixed_dt_mode") || (sc.fixed_dt_mode = Int32(DT_MANUAL))
    end
    j_has(args, "use_dt_bounds") && (sc.use_dt_bounds = j_bool_field(args, "use_dt_bounds", sc.use_dt_bounds))
    j_has(args, "dt_min") && (sc.dt_min = max(j_f64_field(args, "dt_min", sc.dt_min), 1.0e-15))
    j_has(args, "dt_max") && (sc.dt_max = max(j_f64_field(args, "dt_max", sc.dt_max), 1.0e-15))
    j_has(args, "max_steps") && (sc.max_steps = clamp(j_i64_field(args, "max_steps", sc.max_steps), Int64(10), Int64(2_000_000)))
    j_has(args, "stop_ek_min") && (sc.stop_ek_min = j_bool_field(args, "stop_ek_min", sc.stop_ek_min))
    if j_has(args, "ek_min_ev")
        sc.ek_min_ev = max(j_f64_field(args, "ek_min_ev", sc.ek_min_ev), 0.0)
        j_has(args, "stop_ek_min") || (sc.stop_ek_min = true)
    end
    j_has(args, "stop_ek_max") && (sc.stop_ek_max = j_bool_field(args, "stop_ek_max", sc.stop_ek_max))
    if j_has(args, "ek_max_ev")
        sc.ek_max_ev = max(j_f64_field(args, "ek_max_ev", sc.ek_max_ev), 0.0)
        j_has(args, "stop_ek_max") || (sc.stop_ek_max = true)
    end

    ok_sc, err_sc = _validate_solver_config(sc)
    if !ok_sc
        return _tool_text_result("Invalid solver config: " * err_sc; is_error = true)
    end

    _push_agent_snapshot!(app, "set_solver")
    app.params.solver = new_pusher
    sc.user_edited = true
    app.solver_cfg = sc
    _reset_all_spinboxes!(app.spins)
    _rebuild_solver_summary!(app)
    refresh_simulation!(app)
    _notify_agent_mutation!(app, "set_solver (" * app.solver_summary_str * ")")
    return _tool_json_result(_state_summary_json(app))
end

function _tool_set_boundary(app::AppState, args::JsonVal)::Tuple{Bool, JsonVal}
    args.kind == J_OBJ || return _tool_text_result("Expected JSON object"; is_error = true)
    bc = copy_boundary(app.bc)
    if j_has(args, "kind")
        bk = _match_named_choice(j_get(args, "kind"), BOUNDARY_NAMES, Int32(0))
        bk == Int32(0) && return _tool_text_result(
            "Invalid boundary kind (Open, Absorbing Box, Reflecting Box, " *
                "Periodic Box, Absorbing Sphere, Absorbing Shell).";
            is_error = true,
        )
        bc.kind = bk
    end
    if j_has(args, "lo")
        okl, vlo = j_vec3_field(args, "lo", bc.lo)
        okl || return _tool_text_result("'lo' must be [x, y, z]."; is_error = true)
        bc.lo = vlo
    end
    if j_has(args, "hi")
        okh, vhi = j_vec3_field(args, "hi", bc.hi)
        okh || return _tool_text_result("'hi' must be [x, y, z]."; is_error = true)
        bc.hi = vhi
    end
    j_has(args, "r_min") && (bc.r_min = j_f64_field(args, "r_min", bc.r_min))
    j_has(args, "r_max") && (bc.r_max = j_f64_field(args, "r_max", bc.r_max))
    j_has(args, "show_wireframe") && (bc.show_wireframe = j_bool_field(args, "show_wireframe", bc.show_wireframe))

    unit_to_si = app.setup_mode == Int32(SETUP_CUSTOM) ?
        1.0 : _preset_unit_to_si(app.params.scenario)
    ok_bc, err_bc, _ = _validate_boundary(bc, unit_to_si)
    if !ok_bc
        return _tool_text_result("Invalid boundary: " * err_bc; is_error = true)
    end

    _push_agent_snapshot!(app, "set_boundary")
    app.bc = bc
    _reset_all_spinboxes!(app.spins)
    refresh_simulation!(app)
    _notify_agent_mutation!(app, "set_boundary (" * BOUNDARY_NAMES[Int(bc.kind)] * ")")
    return _tool_json_result(_state_summary_json(app))
end

function _pitch_deg_at(
        fm::FieldModel, r_si::Vec3, v_si::Vec3, t::Float64,
    )::JsonVal
    vmag = norm3(v_si)
    vmag > 1.0e-30 || return j_null()
    _, b = eval_eb!(fm, r_si, t)
    if fm.kind == FIELD_KIND_EXPR && fm.expr.domain_err
        return j_null()
    end
    bmag = norm3(b)
    bmag > 1.0e-30 || return j_null()
    ca = clamp(dot3(v_si, b) / (vmag * bmag), -1.0, 1.0)
    return j_num(acos(ca) * (180.0 / Float64(pi)))
end

function _trajectory_analysis_obj(
        d::TrajectoryData, pid::Int32, fm::FieldModel,
        include_samples::Bool, max_points::Int,
    )::JsonVal
    n = min(
        length(d.ts), length(d.xs), length(d.ys), length(d.zs),
        length(d.vxs), length(d.vys), length(d.vzs),
        length(d.energy), length(d.bmag),
    )
    pos_to_m = d.length_scale > 0.0 ? inv(d.length_scale) : 1.0
    e_to_ev = _energy_unit_to_ev(d.energy_unit)
    b_to_t = _b_unit_to_tesla(d.b_unit)

    obj = j_obj(
        "particle_id" => j_int(pid),
        "exit_fate" => j_str(_exit_fate_slug(d.exit_fate)),
        "steps_taken" => j_int(d.steps_taken),
        "n_samples" => j_int(n),
        "t_requested_s" => j_num(d.t_requested),
        "t_simulated_s" => j_num(d.t_simulated),
        "time_capped" => j_bool(d.time_capped),
        "dt_used_s" => j_num(d.dt_used),
        "dt_min_used_s" => j_num(d.dt_min_used),
        "dt_max_used_s" => j_num(d.dt_max_used),
        "was_adaptive" => j_bool(d.was_adaptive),
        "t_gyro_s" => j_num(d.t_gyro),
        "solve_ms" => j_num(d.solve_ms),
        "has_energy_err" => j_bool(d.has_energy_err),
        "rel_energy_err" => d.has_energy_err ? j_num(d.rel_energy_err) : j_null(),
        "has_gc" => j_bool(d.has_gc),
        "error" => j_str(d.error_msg),
    )

    if n > 0
        e0 = d.energy[1] * e_to_ev
        e1 = d.energy[n] * e_to_ev
        emin, emax = extrema(d.energy)
        j_set!(
            obj,
            "energy_ev",
            j_obj(
                "initial" => j_num(e0),
                "final" => j_num(e1),
                "min" => j_num(emin * e_to_ev),
                "max" => j_num(emax * e_to_ev),
                "delta" => j_num(e1 - e0),
            ),
        )

        b0 = d.bmag[1] * b_to_t
        b1 = d.bmag[n] * b_to_t
        bmin_v, bmax_v = extrema(d.bmag)
        j_set!(
            obj,
            "bmag_T",
            j_obj(
                "initial" => j_num(b0),
                "final" => j_num(b1),
                "min" => j_num(bmin_v * b_to_t),
                "max" => j_num(bmax_v * b_to_t),
            ),
        )

        xmin, xmax = extrema(d.xs)
        ymin, ymax = extrema(d.ys)
        zmin, zmax = extrema(d.zs)
        r0 = Vec3(d.xs[1] * pos_to_m, d.ys[1] * pos_to_m, d.zs[1] * pos_to_m)
        r1 = Vec3(d.xs[n] * pos_to_m, d.ys[n] * pos_to_m, d.zs[n] * pos_to_m)
        max_r = 0.0
        vmin_s = Inf
        vmax_s = -Inf
        @inbounds for j in 1:n
            rm = hypot(d.xs[j], d.ys[j], d.zs[j]) * pos_to_m
            isfinite(rm) && rm > max_r && (max_r = rm)
            vm = hypot(d.vxs[j], d.vys[j], d.vzs[j])
            if isfinite(vm)
                vm < vmin_s && (vmin_s = vm)
                vm > vmax_s && (vmax_s = vm)
            end
        end
        j_set!(
            obj,
            "position_m",
            j_obj(
                "start" => j_arr(JsonVal[j_num(r0.x), j_num(r0.y), j_num(r0.z)]),
                "end" => j_arr(JsonVal[j_num(r1.x), j_num(r1.y), j_num(r1.z)]),
                "min" => j_arr(JsonVal[j_num(xmin * pos_to_m), j_num(ymin * pos_to_m), j_num(zmin * pos_to_m)]),
                "max" => j_arr(JsonVal[j_num(xmax * pos_to_m), j_num(ymax * pos_to_m), j_num(zmax * pos_to_m)]),
                "displacement_m" => j_num(norm3(r1 - r0)),
                "max_radius_m" => j_num(max_r),
            ),
        )

        v0 = Vec3(d.vxs[1], d.vys[1], d.vzs[1])
        v1 = Vec3(d.vxs[n], d.vys[n], d.vzs[n])
        j_set!(
            obj,
            "speed_m_s",
            j_obj(
                "initial" => j_num(norm3(v0)),
                "final" => j_num(norm3(v1)),
                "min" => isfinite(vmin_s) ? j_num(vmin_s) : j_null(),
                "max" => isfinite(vmax_s) ? j_num(vmax_s) : j_null(),
            ),
        )
        j_set!(
            obj,
            "pitch_deg",
            j_obj(
                "initial" => _pitch_deg_at(fm, r0, v0, d.ts[1]),
                "final" => _pitch_deg_at(fm, r1, v1, d.ts[n]),
            ),
        )

        if include_samples
            m = min(n, max_points)
            ts_a = JsonVal[]; xs_a = JsonVal[]; ys_a = JsonVal[]; zs_a = JsonVal[]
            vxs_a = JsonVal[]; vys_a = JsonVal[]; vzs_a = JsonVal[]
            en_a = JsonVal[]; bm_a = JsonVal[]
            for s in 1:m
                idx = m == 1 ? 1 : (1 + round(Int, Float64(s - 1) * Float64(n - 1) / Float64(m - 1)))
                idx = clamp(idx, 1, n)
                push!(ts_a, j_num(d.ts[idx]))
                push!(xs_a, j_num(d.xs[idx] * pos_to_m))
                push!(ys_a, j_num(d.ys[idx] * pos_to_m))
                push!(zs_a, j_num(d.zs[idx] * pos_to_m))
                push!(vxs_a, j_num(d.vxs[idx]))
                push!(vys_a, j_num(d.vys[idx]))
                push!(vzs_a, j_num(d.vzs[idx]))
                push!(en_a, j_num(d.energy[idx] * e_to_ev))
                push!(bm_a, j_num(d.bmag[idx] * b_to_t))
            end
            j_set!(
                obj,
                "samples",
                j_obj(
                    "t_s" => j_arr(ts_a),
                    "x_m" => j_arr(xs_a),
                    "y_m" => j_arr(ys_a),
                    "z_m" => j_arr(zs_a),
                    "vx_m_s" => j_arr(vxs_a),
                    "vy_m_s" => j_arr(vys_a),
                    "vz_m_s" => j_arr(vzs_a),
                    "energy_ev" => j_arr(en_a),
                    "bmag_T" => j_arr(bm_a),
                ),
            )
        end
    end
    return obj
end

function _tool_analyze_trajectories(app::AppState, args::JsonVal)::Tuple{Bool, JsonVal}
    app.dirty && refresh_simulation!(app)
    include_samples = j_bool_field(args, "include_samples", false)
    max_pts = clamp(Int(j_i64_field(args, "max_points", Int64(100))), 2, 500)
    filter_pid = Int32(0)
    if j_has(args, "particle_id")
        ok_id, pid_i64 = _json_to_i64_checked(j_get(args, "particle_id"))
        if !ok_id || pid_i64 < Int64(1) || pid_i64 > Int64(typemax(Int32))
            return _tool_text_result(
                "Invalid particle_id (must be an integer in 1..2147483647).";
                is_error = true,
            )
        end
        filter_pid = Int32(pid_i64)
    end

    fm = _active_field_model(app)
    items = JsonVal[]
    for i in eachindex(app.trajectories)
        pid = i <= length(app.traj_particle_indices) ?
            app.traj_particle_indices[i] : Int32(i)
        if filter_pid > Int32(0) && pid != filter_pid
            continue
        end
        push!(
            items,
            _trajectory_analysis_obj(
                app.trajectories[i], pid, fm, include_samples, max_pts,
            ),
        )
    end
    if filter_pid > Int32(0) && isempty(items)
        return _tool_text_result(
            "No traced trajectory found for particle_id=" * string(filter_pid);
            is_error = true,
        )
    end

    res = j_obj(
        "count" => j_int(length(items)),
        "ensemble_summary" => j_str(app.ensemble_str),
        "trajectories" => j_arr(items),
    )
    return _tool_json_result(res)
end

function _tool_eval_field(app::AppState, args::JsonVal)::Tuple{Bool, JsonVal}
    args.kind == J_OBJ || return _tool_text_result("Expected JSON object"; is_error = true)
    pts_v = j_get(args, "points")
    if pts_v.kind != J_ARR || isempty(pts_v.arr) || length(pts_v.arr) > 256
        return _tool_text_result(
            "'points' must be an array of 1..256 [x, y, z] or [x, y, z, t] coordinates (SI).";
            is_error = true,
        )
    end
    t_default = j_f64_field(args, "t", 0.0)
    fm = _active_field_model(app)
    !isempty(fm.error_msg) && return _tool_text_result(
        "Active field has an error: " * fm.error_msg; is_error = true,
    )

    out = JsonVal[]
    for item in pts_v.arr
        if item.kind != J_ARR || (length(item.arr) != 3 && length(item.arr) != 4)
            return _tool_text_result(
                "Each point must be [x, y, z] or [x, y, z, t]."; is_error = true,
            )
        end
        a = item.arr
        for k in eachindex(a)
            a[k].kind == J_NUM || return _tool_text_result(
                "Point coordinates must be numbers."; is_error = true,
            )
        end
        r = Vec3(a[1].n, a[2].n, a[3].n)
        t = length(a) == 4 ? a[4].n : t_default
        e_vec, b_vec = eval_eb!(fm, r, t)
        dom_err = (fm.kind == FIELD_KIND_EXPR && fm.expr.domain_err) ||
            !isfinite3(e_vec) || !isfinite3(b_vec)
        push!(
            out,
            j_obj(
                "position_m" => j_arr(JsonVal[j_num(r.x), j_num(r.y), j_num(r.z)]),
                "t_s" => j_num(t),
                "E_V_m" => j_arr(JsonVal[j_num(e_vec.x), j_num(e_vec.y), j_num(e_vec.z)]),
                "B_T" => j_arr(JsonVal[j_num(b_vec.x), j_num(b_vec.y), j_num(b_vec.z)]),
                "Emag_V_m" => j_num(norm3(e_vec)),
                "Bmag_T" => j_num(norm3(b_vec)),
                "domain_error" => j_bool(dom_err),
            ),
        )
    end
    return _tool_json_result(j_obj("field" => j_str(fm.summary), "results" => j_arr(out)))
end

function _tool_set_view(app::AppState, args::JsonVal)::Tuple{Bool, JsonVal}
    args.kind == J_OBJ || return _tool_text_result("Expected JSON object"; is_error = true)
    reset_cam = j_bool_field(args, "reset_camera", false)
    cam_az = app.cam.az
    cam_el = app.cam.el
    cam_zoom = app.cam.zoom
    if reset_cam
        cam_scen = app.setup_mode == Int32(SETUP_CUSTOM) ? Int32(0) : app.params.scenario
        tmp_cam = Camera3D()
        reset_camera!(tmp_cam, cam_scen)
        cam_az = tmp_cam.az
        cam_el = tmp_cam.el
        cam_zoom = tmp_cam.zoom
    end
    has_cam = false
    if j_has(args, "camera")
        cv = j_get(args, "camera")
        cv.kind == J_OBJ || return _tool_text_result("'camera' must be an object."; is_error = true)
        has_cam = true
        j_has(cv, "az") && (cam_az = Float32(j_f64_field(cv, "az", Float64(cam_az))))
        j_has(cv, "el") && (cam_el = clamp(Float32(j_f64_field(cv, "el", Float64(cam_el))), -1.52f0, 1.52f0))
        j_has(cv, "zoom") && (cam_zoom = clamp(Float32(j_f64_field(cv, "zoom", Float64(cam_zoom))), 0.35f0, 4.0f0))
    end

    new_pm = app.plot_mode
    plot_changed = false
    slice_changed = false
    if j_has(args, "plot_mode")
        pm = _match_named_choice(j_get(args, "plot_mode"), PLOT_MODE_NAMES, Int32(0))
        pm == Int32(0) && return _tool_text_result("Invalid plot_mode."; is_error = true)
        new_pm = pm
        plot_changed = true
        pm == Int32(4) && (slice_changed = true)
    end
    new_ps = app.plot_scope
    if j_has(args, "plot_scope")
        ps = _match_named_choice(j_get(args, "plot_scope"), PLOT_SCOPE_NAMES, Int32(0))
        ps == Int32(0) && return _tool_text_result("Invalid plot_scope."; is_error = true)
        new_ps = ps
        plot_changed = true
    end
    new_sp = app.slice_plane
    if j_has(args, "slice_plane")
        sp = _match_named_choice(j_get(args, "slice_plane"), SLICE_PLANE_NAMES, Int32(0))
        sp == Int32(0) && return _tool_text_result("Invalid slice_plane."; is_error = true)
        new_sp = sp
        slice_changed = true
    end
    new_sq = app.slice_qty
    if j_has(args, "slice_qty")
        sq = _match_named_choice(j_get(args, "slice_qty"), SLICE_QTY_NAMES, Int32(0))
        sq == Int32(0) && return _tool_text_result("Invalid slice_qty."; is_error = true)
        new_sq = sq
        slice_changed = true
    end
    new_sf = app.slice_frac
    if j_has(args, "slice_frac")
        new_sf = clamp(Float32(j_f64_field(args, "slice_frac", Float64(new_sf))), 0.0f0, 1.0f0)
        slice_changed = true
    end
    new_show_full = j_has(args, "show_full") ?
        j_bool_field(args, "show_full", app.params.show_full) : app.params.show_full
    new_show_gc = j_has(args, "show_gc") ?
        j_bool_field(args, "show_gc", app.params.show_gc) : app.params.show_gc
    new_show_guides = j_has(args, "show_guides") ?
        j_bool_field(args, "show_guides", app.params.show_guides) : app.params.show_guides
    new_cm = app.color_mode
    if j_has(args, "color_mode")
        cm = _match_named_choice(j_get(args, "color_mode"), COLOR_MODE_NAMES, Int32(0))
        cm == Int32(0) && return _tool_text_result("Invalid color_mode."; is_error = true)
        new_cm = cm
    end
    new_tp = app.theme_preset
    if j_has(args, "theme")
        tp = _match_named_choice(j_get(args, "theme"), THEME_PRESET_NAMES, Int32(0))
        tp == Int32(0) && return _tool_text_result(
            "Invalid theme (Dark, Light, Starship, or High Contrast)."; is_error = true,
        )
        new_tp = tp
        new_tp != app.theme_preset && (plot_changed = true)
    end
    new_den = app.ui_density
    if j_has(args, "density")
        dn = _match_named_choice(j_get(args, "density"), DENSITY_NAMES, Int32(0))
        dn == Int32(0) && return _tool_text_result(
            "Invalid density (Compact, Standard, or Comfortable)."; is_error = true,
        )
        new_den = dn
    end
    has_play_frac = j_has(args, "play_frac")
    new_play_frac = has_play_frac ?
        clamp(Float32(j_f64_field(args, "play_frac", Float64(app.play_frac))), 0.02f0, 1.0f0) :
        app.play_frac
    new_st = app.sidebar_tab
    if j_has(args, "sidebar_tab")
        st = _match_named_choice(j_get(args, "sidebar_tab"), SIDEBAR_TABS, Int32(0))
        st == Int32(0) && return _tool_text_result("Invalid sidebar_tab."; is_error = true)
        new_st = st
    end

    if reset_cam
        cam_scen = app.setup_mode == Int32(SETUP_CUSTOM) ? Int32(0) : app.params.scenario
        reset_camera!(app.cam, cam_scen)
    end
    if has_cam
        app.cam.az = cam_az
        app.cam.el = cam_el
        app.cam.zoom = cam_zoom
    end
    app.plot_mode = new_pm
    app.plot_scope = new_ps
    app.slice_plane = new_sp
    app.slice_qty = new_sq
    app.slice_frac = new_sf
    app.params.show_full = new_show_full
    if new_show_gc != app.params.show_gc
        app.params.show_gc = new_show_gc
        refresh_simulation!(app)
    end
    app.params.show_guides = new_show_guides
    app.color_mode = new_cm
    app.theme_preset = new_tp
    app.ui_density = new_den
    if has_play_frac
        app.playing = false
        app.play_frac = new_play_frac
    end
    app.sidebar_tab = new_st

    app.dirty && refresh_simulation!(app)
    plot_changed && app.plot_mode <= Int32(3) && update_plot_views!(app)
    plot_changed && _rebuild_ensemble_table!(app)
    if slice_changed || (app.plot_mode == Int32(4) && app.slice_dirty)
        app.slice_dirty = true
        app.plot_mode == Int32(4) && _refresh_slice!(app)
    end
    _notify_agent_mutation!(app, "set_view")
    return _tool_json_result(_state_summary_json(app))
end

function _tool_capture_screenshot(app::AppState, args::JsonVal)::Tuple{Bool, JsonVal}
    width = clamp(Int(j_i64_field(args, "width", Int64(800))), 320, 1920)
    height = clamp(Int(j_i64_field(args, "height", Int64(500))), 240, 1200)
    out_path = String(strip(j_str_field(args, "path", "")))
    return_image = j_bool_field(args, "return_image", true)

    app.dirty && refresh_simulation!(app)
    app.plot_mode == Int32(4) && app.slice_dirty && _refresh_slice!(app)

    use_tmp = isempty(out_path)
    target = use_tmp ? tempname() * ".png" : out_path
    ok = false
    bytes = UInt8[]
    try
        ok = render_app_to_png_file(app, target; width = width, height = height)
        if ok && return_image
            bytes = read(target)
        end
    catch
        ok = false
    finally
        if use_tmp && isfile(target)
            try
                rm(target; force = true)
            catch
            end
        end
    end
    ok || return _tool_text_result("Failed to render screenshot."; is_error = true)

    meta = j_obj("width" => j_int(width), "height" => j_int(height))
    use_tmp || j_set!(meta, "path", j_str(abspath(target)))
    isempty(bytes) || j_set!(meta, "bytes", j_int(length(bytes)))

    items = JsonVal[j_obj("type" => j_str("text"), "text" => j_str(json_string(meta)))]
    if return_image
        push!(
            items,
            j_obj(
                "type" => j_str("image"),
                "data" => j_str(base64_encode(bytes)),
                "mimeType" => j_str("image/png"),
            ),
        )
    end
    use_tmp || _notify_agent_mutation!(app, "saved " * basename(target))
    return false, j_arr(items)
end

function _tool_export_outputs(app::AppState, args::JsonVal)::Tuple{Bool, JsonVal}
    args.kind == J_OBJ || return _tool_text_result("Expected JSON object"; is_error = true)
    kind = lowercase(String(strip(j_str_field(args, "kind", ""))))
    raw_path = String(strip(j_str_field(args, "path", "")))
    isempty(kind) && return _tool_text_result("Missing 'kind'."; is_error = true)
    isempty(raw_path) && return _tool_text_result("Missing 'path'."; is_error = true)

    app.dirty && refresh_simulation!(app)

    if kind == "trajectory_vtp" || kind == "trajectory_vtk"
        saved_fmt = app.export_format
        saved_scope = app.export_scope
        saved_gc = app.export_include_gc
        ok = false
        try
            app.export_format = kind == "trajectory_vtk" ? Int32(2) : Int32(1)
            if j_has(args, "scope")
                sc = _match_named_choice(j_get(args, "scope"), PLOT_SCOPE_NAMES, Int32(0))
                sc == Int32(0) && return _tool_text_result(
                    "Invalid scope (All or Selected)."; is_error = true,
                )
                app.export_scope = sc
            else
                app.export_scope = Int32(1)
            end
            app.export_include_gc = j_bool_field(args, "include_gc", true)
            ok = _export_trajectories_to_path!(app, raw_path; infer_format = false)
        finally
            app.export_format = saved_fmt
            app.export_scope = saved_scope
            app.export_include_gc = saved_gc
        end
        ok || return _tool_text_result(app.export_status_str; is_error = true)
        want_ext = kind == "trajectory_vtk" ? ".vtk" : ".vtp"
        ext = lowercase(splitext(raw_path)[2])
        eff_path = if ext == want_ext
            raw_path
        elseif ext == ".vtp" || ext == ".vtk"
            splitext(raw_path)[1] * want_ext
        else
            raw_path * want_ext
        end
        files = JsonVal[j_str(abspath(eff_path))]
        gc_p = _gc_companion_path(eff_path, want_ext)
        isfile(gc_p) && push!(files, j_str(abspath(gc_p)))
        _notify_agent_mutation!(app, "exported " * basename(eff_path))
        return _tool_json_result(
            j_obj("status" => j_str(app.export_status_str), "files" => j_arr(files)),
        )
    elseif kind == "plot_csv"
        if app.plot_mode > Int32(3)
            mode_lbl = app.plot_mode == Int32(4) ? "Field Slice" : "Ensemble"
            return _tool_text_result(
                "plot_csv exports 1D telemetry charts (plot_mode 1..3); " *
                    "current plot_mode is " * mode_lbl * ".";
                is_error = true,
            )
        end
        update_plot_views!(app)
        ok = false
        io_err = ""
        try
            parent = dirname(abspath(raw_path))
            isdir(parent) || mkpath(parent)
            ok = export_plot_csv(raw_path, app.series_views)
        catch err
            io_err = @_caught_error_msg(err)
            ok = false
        end
        if !ok
            msg = isempty(io_err) ? "Failed to export plot CSV." :
                ("Failed to export plot CSV: " * io_err)
            return _tool_text_result(msg; is_error = true)
        end
        _notify_agent_mutation!(app, "exported " * basename(raw_path))
        return _tool_json_result(j_obj("files" => j_arr(JsonVal[j_str(abspath(raw_path))])))
    elseif kind == "plot_png"
        if app.plot_mode > Int32(3)
            return _tool_text_result(
                "plot_png exports 1D telemetry charts (plot_mode 1..3); " *
                    "use capture_screenshot for Field Slice or Ensemble.";
                is_error = true,
            )
        end
        update_plot_views!(app)
        pw = clamp(Int(j_i64_field(args, "width", Int64(960))), 320, 2560)
        ph = clamp(Int(j_i64_field(args, "height", Int64(540))), 240, 1440)
        ok = false
        io_err = ""
        try
            parent = dirname(abspath(raw_path))
            isdir(parent) || mkpath(parent)
            th = _resolve_base_theme(app.theme_preset)
            ok = export_plot_png(
                raw_path, app.series_views, app.plot_config, app.plot_state,
                _get_agent_atlas();
                width = pw, height = ph, theme = th,
            )
        catch err
            io_err = @_caught_error_msg(err)
            ok = false
        end
        if !ok
            msg = isempty(io_err) ? "Failed to export plot PNG." :
                ("Failed to export plot PNG: " * io_err)
            return _tool_text_result(msg; is_error = true)
        end
        _notify_agent_mutation!(app, "exported " * basename(raw_path))
        return _tool_json_result(j_obj("files" => j_arr(JsonVal[j_str(abspath(raw_path))])))
    end
    return _tool_text_result(
        "Unknown export kind '$kind' " *
            "(expected trajectory_vtp, trajectory_vtk, plot_csv, or plot_png).";
        is_error = true,
    )
end

function _schema_prop(typ::String, desc::String)::JsonVal
    return j_obj("type" => j_str(typ), "description" => j_str(desc))
end

function _schema_enum(vals::Vector{String}, desc::String)::JsonVal
    return j_obj(
        "type" => j_str("string"),
        "enum" => j_arr(JsonVal[j_str(v) for v in vals]),
        "description" => j_str(desc),
    )
end

function _schema_tool(
        name::String, desc::String, props::JsonVal, req::Vector{String} = String[],
    )::JsonVal
    schema = j_obj("type" => j_str("object"), "properties" => props)
    isempty(req) || j_set!(schema, "required", j_arr(JsonVal[j_str(r) for r in req]))
    return j_obj("name" => j_str(name), "description" => j_str(desc), "inputSchema" => schema)
end

function agent_tool_schemas()::JsonVal
    vec3_prop = (desc::String) -> j_obj(
        "type" => j_str("array"),
        "items" => j_obj("type" => j_str("number")),
        "description" => j_str(desc),
    )

    tools = JsonVal[
        _schema_tool(
            "get_state",
            "Inspect the full live TestParticleGUI configuration, active EM field, " *
                "particles, solver, boundary conditions, display settings, and diagnostics.",
            j_obj(),
        ),
        _schema_tool(
            "set_preset",
            "Switch to a built-in preset scenario (Earth Dipole, ExB Drift, " *
                "Reconnection X-Line, Curvature Drift) and optionally adjust parameters.",
            j_obj(
                "scenario" => _schema_enum(SCENARIO_NAMES, "Preset scenario name"),
                "species" => _schema_enum(SPECIES_NAMES, "Particle species"),
                "p1" => _schema_prop("number", "Scenario slider 1 value"),
                "p2" => _schema_prop("number", "Scenario slider 2 value"),
                "p3" => _schema_prop("number", "Scenario slider 3 value"),
                "p4" => _schema_prop("number", "Scenario slider 4 (time) value"),
                "ek_mev" => _schema_prop("number", "Dipole energy [MeV]"),
                "pitch_deg" => _schema_prop("number", "Dipole pitch angle [deg]"),
                "l_shell" => _schema_prop("number", "Dipole L-shell [Re]"),
                "t_end" => _schema_prop("number", "Simulation duration [s]"),
            ),
        ),
        _schema_tool(
            "set_field",
            "Configure the EM field in Custom mode: built-in preset, sandboxed " *
                "analytical expressions (assigning Bx/By/Bz and optional Ex/Ey/Ez in SI " *
                "using x, y, z, t, r, rho), or external .vtk/.vti/.vtr/.field file.",
            j_obj(
                "source" => _schema_enum(String["preset", "analytical", "file"], "Field source"),
                "scenario" => _schema_enum(SCENARIO_NAMES, "Preset field when source=preset"),
                "code" => _schema_prop("string", "Analytical field code (SI)"),
                "template" => _schema_prop("integer", "Built-in analytical template 1..4"),
                "path" => _schema_prop("string", "Path to .vtk, .vti, .vtr, or .field file"),
                "interp_order" => _schema_enum(String["linear", "cubic"], "Grid interpolation"),
                "use_grid_bounds" => _schema_prop("boolean", "Set absorbing box to grid bounds"),
            ),
        ),
        _schema_tool(
            "set_particles",
            "Configure Custom mode relativity, duration t_end, and either an explicit " *
                "list of up to 32 particles or a parametric batch sweep.",
            j_obj(
                "relativistic" => _schema_prop(
                    "boolean",
                    "Use relativistic kinematics (always enabled for Vay and HigueraCary)",
                ),
                "t_end" => _schema_prop("number", "Simulation duration [s]"),
                "selected_particle" => _schema_prop("integer", "1-based selected particle index"),
                "particles" => j_obj(
                    "type" => j_str("array"),
                    "description" => j_str("Array of particle specs (position, velocity or ek_ev/pitch_deg/azim_deg)"),
                ),
                "batch" => j_obj(
                    "type" => j_str("object"),
                    "description" => j_str("Batch sweep: {param: pitch|energy|phase|x|y|z, count: 2..32, min, max, log_scale}"),
                ),
            ),
        ),
        _schema_tool(
            "set_solver",
            "Configure pusher (Boris, MB4, MB6, Vay, HigueraCary), " *
                "fixed/adaptive stepping, and stopping criteria.",
            j_obj(
                "pusher" => _schema_prop(
                    "string",
                    "Time integration scheme: Boris, MB4, MB6, Vay, or HigueraCary. " *
                        "Accepts HC, MultistepBoris4, and MultistepBoris6 aliases; " *
                        "names are case-insensitive and ignore spaces, hyphens, " *
                        "and underscores. Vay and HigueraCary are relativistic.",
                ),
                "step_mode" => _schema_enum(STEP_MODE_NAMES, "Fixed or Adaptive gyroperiod stepping"),
                "fixed_dt_mode" => _schema_enum(FIXED_DT_MODE_NAMES, "Auto steps/gyro or manual dt"),
                "steps_per_gyro" => _schema_prop("integer", "Steps per gyroperiod (4..2000)"),
                "manual_dt" => _schema_prop("number", "Manual time step [s]"),
                "use_dt_bounds" => _schema_prop("boolean", "Clamp adaptive dt to [dt_min, dt_max]"),
                "dt_min" => _schema_prop("number", "Minimum dt [s]"),
                "dt_max" => _schema_prop("number", "Maximum dt [s]"),
                "max_steps" => _schema_prop("integer", "Maximum integration steps"),
                "stop_ek_min" => _schema_prop("boolean", "Stop below ek_min_ev"),
                "ek_min_ev" => _schema_prop("number", "Lower energy cutoff [eV]"),
                "stop_ek_max" => _schema_prop("boolean", "Stop above ek_max_ev"),
                "ek_max_ev" => _schema_prop("number", "Upper energy cutoff [eV]"),
            ),
        ),
        _schema_tool(
            "set_boundary",
            "Configure simulation domain boundary conditions and 3D wireframe overlay.",
            j_obj(
                "kind" => _schema_enum(BOUNDARY_NAMES, "Boundary type"),
                "lo" => vec3_prop("Box minimum [x, y, z]"),
                "hi" => vec3_prop("Box maximum [x, y, z]"),
                "r_min" => _schema_prop("number", "Inner radius for Absorbing Shell"),
                "r_max" => _schema_prop("number", "Outer radius for Sphere/Shell"),
                "show_wireframe" => _schema_prop("boolean", "Show 3D boundary wireframe"),
            ),
        ),
        _schema_tool(
            "analyze_trajectories",
            "Return SI-unit per-particle diagnostics (exit fate, energy error, gyroperiod, " *
                "energy/field/position extrema, initial/final pitch angle) and optional downsampled samples.",
            j_obj(
                "particle_id" => _schema_prop("integer", "Optional 1-based particle ID filter"),
                "include_samples" => _schema_prop("boolean", "Include downsampled SI time series"),
                "max_points" => _schema_prop("integer", "Max sample points per particle (2..500)"),
            ),
        ),
        _schema_tool(
            "eval_field",
            "Evaluate the active EM field (E in V/m, B in T) at 1..256 SI coordinates.",
            j_obj(
                "points" => j_obj(
                    "type" => j_str("array"),
                    "description" => j_str("Array of [x, y, z] or [x, y, z, t] points in SI (m, s)"),
                ),
                "t" => _schema_prop("number", "Default time t [s] when point has 3 coords"),
            ),
            String["points"],
        ),
        _schema_tool(
            "set_view",
            "Update 3D camera, telemetry plot mode, 2D field slice, orbit overlays, or theme.",
            j_obj(
                "reset_camera" => _schema_prop("boolean", "Reset camera to default framing"),
                "camera" => _schema_prop("object", "Optional {az, el, zoom}"),
                "plot_mode" => _schema_enum(PLOT_MODE_NAMES, "Telemetry panel mode"),
                "plot_scope" => _schema_enum(PLOT_SCOPE_NAMES, "All or Selected"),
                "slice_plane" => _schema_enum(SLICE_PLANE_NAMES, "2D slice plane"),
                "slice_qty" => _schema_enum(SLICE_QTY_NAMES, "2D slice quantity"),
                "slice_frac" => _schema_prop("number", "Slice position fraction 0..1"),
                "show_full" => _schema_prop("boolean", "Show full orbit"),
                "show_gc" => _schema_prop("boolean", "Show guiding center"),
                "show_guides" => _schema_prop("boolean", "Show field guides"),
                "color_mode" => _schema_enum(COLOR_MODE_NAMES, "Multi-particle coloring mode"),
                "theme" => _schema_enum(THEME_PRESET_NAMES, "UI theme preset"),
                "density" => _schema_enum(DENSITY_NAMES, "UI layout density preset"),
                "play_frac" => _schema_prop("number", "Playback fraction 0.02..1.0"),
                "sidebar_tab" => _schema_enum(SIDEBAR_TABS, "Active sidebar tab"),
            ),
        ),
        _schema_tool(
            "capture_screenshot",
            "Render the live TestParticleGUI view (3D viewport + telemetry) to PNG, " *
                "optionally saving to disk and/or returning the image directly.",
            j_obj(
                "path" => _schema_prop("string", "Optional PNG file path to write"),
                "width" => _schema_prop("integer", "Image width (320..1920, default 800)"),
                "height" => _schema_prop("integer", "Image height (240..1200, default 500)"),
                "return_image" => _schema_prop("boolean", "Return inline PNG image (default true)"),
            ),
        ),
        _schema_tool(
            "export_outputs",
            "Export simulation results to ParaView VTK PolyData (.vtp/.vtk), plot CSV, or plot PNG.",
            j_obj(
                "kind" => _schema_enum(
                    String["trajectory_vtp", "trajectory_vtk", "plot_csv", "plot_png"],
                    "Output format",
                ),
                "path" => _schema_prop("string", "Destination file path"),
                "scope" => _schema_enum(PLOT_SCOPE_NAMES, "All or Selected (for VTK export)"),
                "include_gc" => _schema_prop("boolean", "Write companion guiding-center VTK file"),
                "width" => _schema_prop("integer", "Width for plot_png"),
                "height" => _schema_prop("integer", "Height for plot_png"),
            ),
            String["kind", "path"],
        ),
    ]
    return j_arr(tools)
end

function dispatch_agent_tool!(
        app::AppState, name::String, args::JsonVal,
    )::Tuple{Bool, JsonVal}
    if name == "get_state"
        return _tool_get_state(app)
    elseif name == "set_preset"
        return _tool_set_preset(app, args)
    elseif name == "set_field"
        return _tool_set_field(app, args)
    elseif name == "set_particles"
        return _tool_set_particles(app, args)
    elseif name == "set_solver"
        return _tool_set_solver(app, args)
    elseif name == "set_boundary"
        return _tool_set_boundary(app, args)
    elseif name == "analyze_trajectories"
        return _tool_analyze_trajectories(app, args)
    elseif name == "eval_field"
        return _tool_eval_field(app, args)
    elseif name == "set_view"
        return _tool_set_view(app, args)
    elseif name == "capture_screenshot"
        return _tool_capture_screenshot(app, args)
    elseif name == "export_outputs"
        return _tool_export_outputs(app, args)
    end
    return _tool_text_result("Unknown tool: " * name; is_error = true)
end
