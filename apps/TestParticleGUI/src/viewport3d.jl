mutable struct Camera3D
    az::Float32
    el::Float32
    zoom::Float32
    dragging::Bool
    last_mx::Float32
    last_my::Float32
end

function Camera3D()
    cam = Camera3D(4.46f0, 0.39f0, 1.0f0, false, 0.0f0, 0.0f0)
    return cam
end

function reset_camera!(cam::Camera3D, scenario::Int32)::Nothing
    if scenario == Int32(SCENARIO_DIPOLE)
        cam.az = 4.46f0
        cam.el = 0.39f0
    elseif scenario == Int32(SCENARIO_EXB)
        cam.az = 4.01f0
        cam.el = 0.42f0
    elseif scenario == Int32(SCENARIO_XLINE)
        cam.az = 4.18f0
        cam.el = 0.36f0
    else
        cam.az = 4.05f0
        cam.el = 0.4f0
    end
    cam.zoom = 1.0f0
    cam.dragging = false
    return nothing
end

@inline function _camera_basis(az::Float32, el::Float32)
    sa, ca = sincos(az)
    se, ce = sincos(el)
    right = (Float32(-sa), Float32(ca), 0.0f0)
    up = (Float32(-se * ca), Float32(-se * sa), Float32(ce))
    fwd = (Float32(ce * ca), Float32(ce * sa), Float32(se))
    return right, up, fwd
end

@inline function project_point(
        cam::Camera3D,
        center::Vec3f,
        inv_span::Float32,
        r::Rect,
        x::Float64,
        y::Float64,
        z::Float64,
    )::NTuple{3, Float32}
    nx = (Float32(x) - center.x) * inv_span
    ny = (Float32(y) - center.y) * inv_span
    nz = (Float32(z) - center.z) * inv_span

    right, up, fwd = _camera_basis(cam.az, cam.el)
    u = nx * right[1] + ny * right[2] + nz * right[3]
    v = nx * up[1] + ny * up[2] + nz * up[3]
    d = nx * fwd[1] + ny * fwd[2] + nz * fwd[3]

    persp = 1.0f0 / (1.0f0 - clamp(d * 0.22f0, -0.65f0, 0.65f0))
    scale = 0.42f0 * min(r.w, r.h) * cam.zoom * persp
    sx = r.x + 0.5f0 * r.w + u * scale
    sy = r.y + 0.5f0 * r.h - v * scale
    return (sx, sy, d)
end

function handle_viewport_input!(
        cam::Camera3D,
        ui::UIContext,
        r::Rect,
        can_interact::Bool,
    )::Nothing
    inp = ui.input
    if !inp.mouse_down
        cam.dragging = false
    end
    !can_interact && return nothing

    in_rect = inp.mouse_x >= r.x && inp.mouse_x <= r.x + r.w &&
        inp.mouse_y >= r.y && inp.mouse_y <= r.y + r.h

    if in_rect && inp.mouse_clicked && inp.mouse_down
        cam.dragging = true
        cam.last_mx = inp.mouse_x
        cam.last_my = inp.mouse_y
    elseif cam.dragging && inp.mouse_down
        dx = inp.mouse_x - cam.last_mx
        dy = inp.mouse_y - cam.last_my
        cam.az -= dx * 0.008f0
        cam.el = clamp(cam.el + dy * 0.008f0, -1.52f0, 1.52f0)
        cam.last_mx = inp.mouse_x
        cam.last_my = inp.mouse_y
    end

    if in_rect && inp.wheel_y != 0.0f0
        cam.zoom = clamp(cam.zoom * (1.0f0 + inp.wheel_y * 0.1f0), 0.35f0, 4.0f0)
    end
    return nothing
end

@inline function _particle_color(p_idx::Int, light_mode::Bool)::ColorRGBA
    k = mod1(p_idx, 10)
    if light_mode
        k == 1 && return rgba(2, 132, 199)
        k == 2 && return rgba(217, 119, 6)
        k == 3 && return rgba(5, 150, 105)
        k == 4 && return rgba(225, 29, 72)
        k == 5 && return rgba(124, 58, 237)
        k == 6 && return rgba(13, 148, 136)
        k == 7 && return rgba(234, 88, 12)
        k == 8 && return rgba(37, 99, 235)
        k == 9 && return rgba(190, 24, 93)
        return rgba(101, 163, 13)
    end
    k == 1 && return rgba(56, 189, 248)
    k == 2 && return rgba(251, 146, 60)
    k == 3 && return rgba(52, 211, 153)
    k == 4 && return rgba(244, 63, 94)
    k == 5 && return rgba(167, 139, 250)
    k == 6 && return rgba(45, 212, 191)
    k == 7 && return rgba(251, 191, 36)
    k == 8 && return rgba(96, 165, 250)
    k == 9 && return rgba(244, 114, 182)
    return rgba(163, 230, 53)
end

@inline function _time_sync_ndraw(ts::Vector{Float64}, t_cur::Float64)::Int
    n = length(ts)
    n == 0 && return 0
    t_cur <= ts[1] && return 1
    t_cur >= ts[n] && return n
    lo = 1
    hi = n
    @inbounds while lo < hi
        mid = (lo + hi + 1) >>> 1
        if ts[mid] <= t_cur
            lo = mid
        else
            hi = mid - 1
        end
    end
    return lo
end

@inline function _lerp_orbit_color(t::Float32, light_mode::Bool)::ColorRGBA
    s = clamp(t, 0.0f0, 1.0f0)
    if light_mode
        # Deep sky blue -> warm burnt orange
        r = unsafe_trunc(UInt8, round(Int, 14.0f0 + s * (217.0f0 - 14.0f0)))
        g = unsafe_trunc(UInt8, round(Int, 116.0f0 + s * (119.0f0 - 116.0f0)))
        b = unsafe_trunc(UInt8, round(Int, 144.0f0 + s * (6.0f0 - 144.0f0)))
        return rgba(r, g, b)
    end
    # Electric cyan -> solar amber
    r = unsafe_trunc(UInt8, round(Int, 34.0f0 + s * (251.0f0 - 34.0f0)))
    g = unsafe_trunc(UInt8, round(Int, 211.0f0 + s * (146.0f0 - 211.0f0)))
    b = unsafe_trunc(UInt8, round(Int, 238.0f0 + s * (60.0f0 - 238.0f0)))
    return rgba(r, g, b)
end

function _draw_wire_polyline_circle!(
        list::DrawList,
        cam::Camera3D,
        center::Vec3f,
        inv_span::Float32,
        r::Rect,
        col::ColorRGBA,
        width::Float32,
        axis_mode::Int,
        phi::Float64,
        nseg::Int,
        rad::Float64 = 1.0,
    )::Nothing
    sp, cp = sincos(phi)
    prev_x = 0.0f0
    prev_y = 0.0f0
    for i in 0:nseg
        th = 2.0 * Float64(pi) * Float64(i) / Float64(nseg)
        st, ct = sincos(th)
        if axis_mode == 1
            wx, wy, wz = rad * ct, rad * st, 0.0
        else
            wx, wy, wz = rad * ct * cp, rad * ct * sp, rad * st
        end
        sx, sy, _ = project_point(cam, center, inv_span, r, wx, wy, wz)
        if i > 0
            draw!(list, Line(Vec2(prev_x, prev_y), Vec2(sx, sy)), Stroke(col, width))
        end
        prev_x = sx
        prev_y = sy
    end
    return nothing
end

function _draw_dipole_guides!(
        list::DrawList,
        cam::Camera3D,
        center::Vec3f,
        inv_span::Float32,
        r::Rect,
        l_shell::Float64,
        light_mode::Bool,
    )::Nothing
    earth_col = light_mode ? rgba(37, 99, 235, 110) : rgba(96, 165, 250, 120)
    _draw_wire_polyline_circle!(
        list, cam, center, inv_span, r, earth_col, 1.3f0, 1, 0.0, 48
    )
    for m in 0:3
        phi = Float64(m) * (Float64(pi) / 4.0)
        _draw_wire_polyline_circle!(
            list, cam, center, inv_span, r, with_alpha(earth_col, 0x58), 1.0f0, 2, phi, 48
        )
    end

    fl_col = light_mode ? rgba(220, 38, 38, 70) : rgba(248, 113, 113, 85)
    lat_max = acos(sqrt(min(1.0, 1.0 / max(l_shell, 1.05))))
    nphi = 8
    nlat = 36
    for ip in 0:(nphi - 1)
        phi = 2.0 * Float64(pi) * Float64(ip) / Float64(nphi)
        sp, cp = sincos(phi)
        prev_x = 0.0f0
        prev_y = 0.0f0
        for il in 0:(nlat - 1)
            frac = Float64(il) / Float64(nlat - 1)
            lat = -lat_max + 2.0 * lat_max * frac
            sl, cl = sincos(lat)
            rad = l_shell * cl * cl
            sx, sy, _ = project_point(
                cam, center, inv_span, r, rad * cl * cp, rad * cl * sp, rad * sl
            )
            if il > 0
                draw!(list, Line(Vec2(prev_x, prev_y), Vec2(sx, sy)), Stroke(fl_col, 1.0f0))
            end
            prev_x = sx
            prev_y = sy
        end
    end
    return nothing
end

function _draw_plane_grid!(
        list::DrawList,
        cam::Camera3D,
        center::Vec3f,
        inv_span::Float32,
        r::Rect,
        bmin::Vec3,
        bmax::Vec3,
        z_plane::Float64,
        grid_col::ColorRGBA,
        xline_highlight::Bool,
    )::Nothing
    x0 = bmin.x - 0.1 * max(bmax.x - bmin.x, 1.0)
    x1 = bmax.x + 0.1 * max(bmax.x - bmin.x, 1.0)
    y0 = bmin.y - 0.1 * max(bmax.y - bmin.y, 1.0)
    y1 = bmax.y + 0.1 * max(bmax.y - bmin.y, 1.0)
    n_lines = 6
    for i in 0:n_lines
        f = Float64(i) / Float64(n_lines)
        gx = x0 + f * (x1 - x0)
        sx0, sy0, _ = project_point(cam, center, inv_span, r, gx, y0, z_plane)
        sx1, sy1, _ = project_point(cam, center, inv_span, r, gx, y1, z_plane)
        draw!(list, Line(Vec2(sx0, sy0), Vec2(sx1, sy1)), Stroke(grid_col, 1.0f0))

        gy = y0 + f * (y1 - y0)
        tx0, ty0, _ = project_point(cam, center, inv_span, r, x0, gy, z_plane)
        tx1, ty1, _ = project_point(cam, center, inv_span, r, x1, gy, z_plane)
        draw!(list, Line(Vec2(tx0, ty0), Vec2(tx1, ty1)), Stroke(grid_col, 1.0f0))
    end
    if xline_highlight
        ax0, ay0, _ = project_point(cam, center, inv_span, r, 0.0, y0, 0.0)
        ax1, ay1, _ = project_point(cam, center, inv_span, r, 0.0, y1, 0.0)
        draw!(
            list,
            Line(Vec2(ax0, ay0), Vec2(ax1, ay1)),
            Stroke(rgba(250, 204, 21, 170), 1.8f0),
        )
    end
    return nothing
end

function _draw_triad!(
        list::DrawList,
        atlas::SDFFontAtlas,
        cam::Camera3D,
        r::Rect,
        light_mode::Bool,
    )::Nothing
    ox = r.x + 42.0f0
    oy = r.y + r.h - 42.0f0
    len = 24.0f0
    right, up, _ = _camera_basis(cam.az, cam.el)

    bg_col = light_mode ? rgba(248, 250, 252, 210) : rgba(12, 19, 34, 200)
    bd_col = light_mode ? rgba(148, 163, 184, 140) : rgba(56, 189, 248, 70)
    draw!(list, Circle(ox, oy, 30.0f0), Fill(bg_col))
    draw!(list, Circle(ox, oy, 30.0f0), Stroke(bd_col, 1.0f0))

    axes = (
        (1.0f0, 0.0f0, 0.0f0, rgba(248, 113, 113), "X"),
        (0.0f0, 1.0f0, 0.0f0, rgba(52, 211, 153), "Y"),
        (0.0f0, 0.0f0, 1.0f0, rgba(96, 165, 250), "Z"),
    )
    for (ax, ay, az, col, lbl) in axes
        u = ax * right[1] + ay * right[2] + az * right[3]
        v = ax * up[1] + ay * up[2] + az * up[3]
        ex = ox + u * len
        ey = oy - v * len
        draw!(list, Line(Vec2(ox, oy), Vec2(ex, ey)), Stroke(col, 2.0f0))
        lx = ox + u * (len + 7.0f0) - 3.5f0
        ly = oy - v * (len + 7.0f0) - 5.5f0
        draw_sdf_text!(list, atlas, lx, ly, lbl, 11.0f0, col; bold = true)
    end
    return nothing
end

function _draw_boundary_wireframe!(
        list::DrawList,
        cam::Camera3D,
        center::Vec3f,
        inv_span::Float32,
        r::Rect,
        bc::BoundaryConfig,
        light_mode::Bool,
    )::Nothing
    (bc.kind == Int32(BC_OPEN) || !bc.show_wireframe) && return nothing

    col = if bc.kind == Int32(BC_REFLECTING_BOX)
        light_mode ? rgba(5, 150, 105, 150) : rgba(52, 211, 153, 140)
    elseif bc.kind == Int32(BC_PERIODIC_BOX)
        light_mode ? rgba(124, 58, 237, 150) : rgba(167, 139, 250, 140)
    else
        light_mode ? rgba(217, 119, 6, 155) : rgba(251, 191, 36, 140)
    end

    if bc.kind == Int32(BC_ABSORBING_BOX) ||
            bc.kind == Int32(BC_REFLECTING_BOX) ||
            bc.kind == Int32(BC_PERIODIC_BOX)
        x0, y0, z0 = bc.lo.x, bc.lo.y, bc.lo.z
        x1, y1, z1 = bc.hi.x, bc.hi.y, bc.hi.z
        corners = (
            (x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0),
            (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1),
        )
        edges = (
            (1, 2), (2, 3), (3, 4), (4, 1),
            (5, 6), (6, 7), (7, 8), (8, 5),
            (1, 5), (2, 6), (3, 7), (4, 8),
        )
        for (a, b) in edges
            ca = corners[a]
            cb = corners[b]
            ax, ay, _ = project_point(cam, center, inv_span, r, ca[1], ca[2], ca[3])
            bx, by, _ = project_point(cam, center, inv_span, r, cb[1], cb[2], cb[3])
            draw!(list, Line(Vec2(ax, ay), Vec2(bx, by)), Stroke(col, 1.3f0))
        end
    else
        for (axis_m, phi) in ((1, 0.0), (2, 0.0), (2, 0.5 * Float64(pi)))
            _draw_wire_polyline_circle!(
                list, cam, center, inv_span, r, col, 1.3f0, axis_m, phi, 48, bc.r_max,
            )
            if bc.kind == Int32(BC_ABSORBING_SHELL) && bc.r_min > 0.0
                _draw_wire_polyline_circle!(
                    list, cam, center, inv_span, r, with_alpha(col, 0x80),
                    1.1f0, axis_m, phi, 48, bc.r_min,
                )
            end
        end
    end
    return nothing
end

function _draw_single_orbit!(
        list::DrawList,
        cam::Camera3D,
        center::Vec3f,
        inv_span::Float32,
        r::Rect,
        data::TrajectoryData,
        n_draw::Int,
        use_b_grad::Bool,
        solid_col::ColorRGBA,
        stroke_w::Float32,
        head_col::ColorRGBA,
        head_r::Float32,
        light_mode::Bool,
    )::Nothing
    n_total = length(data.xs)
    n_draw >= 2 || return nothing
    b_min_v = 0.0
    b_span = 0.0
    use_b_color = false
    if use_b_grad && !isempty(data.bmag)
        b_min_v, b_max_v = extrema(data.bmag)
        b_span = b_max_v - b_min_v
        use_b_color = b_span > 1.0e-9
    end

    prev_x = 0.0f0
    prev_y = 0.0f0
    @inbounds for i in 1:n_draw
        sx, sy, _ = project_point(
            cam, center, inv_span, r, data.xs[i], data.ys[i], data.zs[i],
        )
        is_break = i <= length(data.periodic_breaks) && data.periodic_breaks[i]
        if i > 1 && !is_break
            col = if use_b_color
                cval = Float32((data.bmag[i] - b_min_v) / b_span)
                _lerp_orbit_color(cval, light_mode)
            else
                solid_col
            end
            draw!(list, Line(Vec2(prev_x, prev_y), Vec2(sx, sy)), Stroke(col, stroke_w))
        end
        prev_x = sx
        prev_y = sy
    end
    if !light_mode
        draw!(
            list, Circle(prev_x, prev_y, head_r + 3.2f0), Fill(with_alpha(head_col, 0x30)),
        )
    end
    draw!(list, Circle(prev_x, prev_y, head_r), Fill(head_col))
    return nothing
end

function _draw_single_gc!(
        list::DrawList,
        cam::Camera3D,
        center::Vec3f,
        inv_span::Float32,
        r::Rect,
        data::TrajectoryData,
        n_draw::Int,
        gc_col::ColorRGBA,
    )::Nothing
    (data.has_gc && length(data.gc_xs) >= 2 && n_draw >= 1) || return nothing
    t_cur = data.ts[n_draw]
    ngc = length(data.gc_xs)
    prev_x = 0.0f0
    prev_y = 0.0f0
    drawn_gc = 0
    @inbounds for i in 1:ngc
        data.gc_ts[i] > t_cur && i > 1 && break
        sx, sy, _ = project_point(
            cam, center, inv_span, r, data.gc_xs[i], data.gc_ys[i], data.gc_zs[i],
        )
        if i > 1
            draw!(list, Line(Vec2(prev_x, prev_y), Vec2(sx, sy)), Stroke(gc_col, 2.2f0))
        end
        prev_x = sx
        prev_y = sy
        drawn_gc = i
    end
    if drawn_gc >= 1
        draw!(list, Circle(prev_x, prev_y, 3.6f0), Fill(gc_col))
    end
    return nothing
end

function _draw_viewport_chrome!(
        list::DrawList,
        ui::UIContext,
        r::Rect,
        cam::Camera3D,
        params::SimParams,
        length_unit::String,
        has_gc_any::Bool,
        hud_label::String,
        orbit_legend_label::String,
        light_mode::Bool,
    )::Nothing
    th = ui.theme
    _draw_triad!(list, ui.atlas, cam, r, light_mode)

    scen_idx = clamp(Int(params.scenario), 1, length(SCENARIO_NAMES))
    base_title = isempty(hud_label) ? SCENARIO_NAMES[scen_idx] : hud_label
    hud_title = base_title * " (" * length_unit * ")"
    hud_sub = "Drag: Rotate  |  Scroll: Zoom"
    pill_w = max(
        248.0f0, min(r.w * 0.55f0, 24.0f0 + 7.2f0 * Float32(length(hud_title))),
    )
    pill_h = 42.0f0
    px = r.x + 12.0f0
    py = r.y + 10.0f0
    pill_bg = light_mode ? rgba(248, 250, 252, 224) : rgba(12, 19, 34, 212)
    pill_bd = light_mode ? rgba(148, 163, 184, 150) : rgba(56, 189, 248, 90)
    draw!(list, RoundedRect(px, py, pill_w, pill_h, 6.0f0), Fill(pill_bg))
    draw!(list, RoundedRect(px, py, pill_w, pill_h, 6.0f0), Stroke(pill_bd, 1.0f0))
    draw_sdf_text!(
        list, ui.atlas, px + 10.0f0, py + 6.0f0, hud_title, 13.0f0, th.text; bold = true,
    )
    draw_sdf_text!(list, ui.atlas, px + 10.0f0, py + 23.0f0, hud_sub, 11.0f0, th.text_muted)

    leg_w = 152.0f0
    leg_h = has_gc_any && params.show_gc ? 42.0f0 : 24.0f0
    lx = r.x + r.w - leg_w - 12.0f0
    ly = r.y + 10.0f0
    if lx > px + pill_w + 10.0f0
        draw!(list, RoundedRect(lx, ly, leg_w, leg_h, 6.0f0), Fill(pill_bg))
        draw!(list, RoundedRect(lx, ly, leg_w, leg_h, 6.0f0), Stroke(pill_bd, 1.0f0))
        orb_c = _lerp_orbit_color(0.25f0, light_mode)
        draw!(list, Circle(lx + 14.0f0, ly + 12.0f0, 4.0f0), Fill(orb_c))
        draw_sdf_text!(
            list, ui.atlas, lx + 24.0f0, ly + 6.0f0, orbit_legend_label, 12.0f0, th.text,
        )
        if has_gc_any && params.show_gc
            gc_c = light_mode ? rgba(225, 29, 72) : rgba(244, 63, 94)
            draw!(list, Circle(lx + 14.0f0, ly + 30.0f0, 4.0f0), Fill(gc_c))
            draw_sdf_text!(
                list, ui.atlas, lx + 24.0f0, ly + 24.0f0, "Guiding Center", 12.0f0, th.text,
            )
        end
    end
    return nothing
end

function draw_viewport3d!(
        list::DrawList,
        ui::UIContext,
        r::Rect,
        cam::Camera3D,
        data::TrajectoryData,
        params::SimParams,
        play_frac::Float32,
        light_mode::Bool;
        hud_label::String = "",
        is_custom::Bool = !isempty(hud_label),
    )::Nothing
    (r.w <= 8.0f0 || r.h <= 8.0f0) && return nothing
    th = ui.theme

    if light_mode
        draw!(list, RoundedRect(r.x, r.y, r.w, r.h, th.radius_md), Fill(th.surface))
    else
        draw!(
            list,
            RoundedRect(r.x, r.y, r.w, r.h, th.radius_md),
            GradientFill(rgba(7, 11, 24), rgba(15, 23, 44), 90.0f0, true),
        )
    end
    draw!(list, RoundedRect(r.x, r.y, r.w, r.h, th.radius_md), Stroke(th.border, 1.0f0))

    bmin = data.bounds_min
    bmax = data.bounds_max
    cx = Float32(0.5 * (bmin.x + bmax.x))
    cy = Float32(0.5 * (bmin.y + bmax.y))
    cz = Float32(0.5 * (bmin.z + bmax.z))
    center = Vec3f(cx, cy, cz)
    span = max(
        Float32(bmax.x - bmin.x),
        Float32(bmax.y - bmin.y),
        Float32(bmax.z - bmin.z),
        1.0f-3,
    )
    inv_span = 1.0f0 / (0.55f0 * span)

    if params.show_guides
        grid_col = light_mode ? rgba(15, 23, 42, 24) : rgba(56, 189, 248, 28)
        if !is_custom && params.scenario == Int32(SCENARIO_DIPOLE)
            _draw_dipole_guides!(list, cam, center, inv_span, r, params.p3, light_mode)
        elseif !is_custom && params.scenario == Int32(SCENARIO_XLINE)
            _draw_plane_grid!(
                list, cam, center, inv_span, r, bmin, bmax, 0.0, grid_col, true,
            )
        else
            _draw_plane_grid!(
                list, cam, center, inv_span, r, bmin, bmax, bmin.z, grid_col, false,
            )
        end
    end

    _draw_boundary_wireframe!(
        list, cam, center, inv_span, r, data.boundary_snap, light_mode,
    )

    n_total = length(data.xs)
    n_draw = n_total > 0 ? clamp(round(Int, Float64(play_frac) * n_total), 1, n_total) : 0
    if params.show_full
        _draw_single_orbit!(
            list, cam, center, inv_span, r, data, n_draw,
            true, _lerp_orbit_color(0.25f0, light_mode), 1.7f0,
            rgba(251, 191, 36), 3.6f0, light_mode,
        )
    end
    if params.show_gc
        gc_col = light_mode ? rgba(225, 29, 72) : rgba(244, 63, 94)
        _draw_single_gc!(list, cam, center, inv_span, r, data, n_draw, gc_col)
    end

    _draw_viewport_chrome!(
        list, ui, r, cam, params, data.length_unit, data.has_gc,
        hud_label, "Full Orbit", light_mode,
    )
    return nothing
end

function draw_viewport3d_ensemble!(
        list::DrawList,
        ui::UIContext,
        r::Rect,
        cam::Camera3D,
        trajectories::Vector{TrajectoryData},
        traj_particle_indices::Vector{Int32},
        selected_particle::Int32,
        unified_bmin::Vec3,
        unified_bmax::Vec3,
        params::SimParams,
        play_frac::Float32,
        light_mode::Bool;
        hud_label::String = "",
        is_custom::Bool = true,
        color_by_b::Bool = false,
        legend_label::String = "Particles",
    )::Nothing
    if length(trajectories) <= 1
        d0 = isempty(trajectories) ? TrajectoryData() : trajectories[1]
        return draw_viewport3d!(
            list, ui, r, cam, d0, params, play_frac, light_mode;
            hud_label = hud_label, is_custom = is_custom,
        )
    end
    (r.w <= 8.0f0 || r.h <= 8.0f0) && return nothing
    th = ui.theme

    if light_mode
        draw!(list, RoundedRect(r.x, r.y, r.w, r.h, th.radius_md), Fill(th.surface))
    else
        draw!(
            list,
            RoundedRect(r.x, r.y, r.w, r.h, th.radius_md),
            GradientFill(rgba(7, 11, 24), rgba(15, 23, 44), 90.0f0, true),
        )
    end
    draw!(list, RoundedRect(r.x, r.y, r.w, r.h, th.radius_md), Stroke(th.border, 1.0f0))

    bmin = unified_bmin
    bmax = unified_bmax
    center = Vec3f(
        Float32(0.5 * (bmin.x + bmax.x)),
        Float32(0.5 * (bmin.y + bmax.y)),
        Float32(0.5 * (bmin.z + bmax.z)),
    )
    span = max(
        Float32(bmax.x - bmin.x),
        Float32(bmax.y - bmin.y),
        Float32(bmax.z - bmin.z),
        1.0f-3,
    )
    inv_span = 1.0f0 / (0.55f0 * span)

    if params.show_guides
        grid_col = light_mode ? rgba(15, 23, 42, 24) : rgba(56, 189, 248, 28)
        _draw_plane_grid!(
            list, cam, center, inv_span, r, bmin, bmax, bmin.z, grid_col, false,
        )
    end

    d_ref = trajectories[1]
    _draw_boundary_wireframe!(
        list, cam, center, inv_span, r, d_ref.boundary_snap, light_mode,
    )

    t_max_sim = 0.0
    @inbounds for k in eachindex(trajectories)
        dk = trajectories[k]
        if !isempty(dk.ts) && dk.ts[end] > t_max_sim
            t_max_sim = dk.ts[end]
        end
    end
    t_cur = Float64(play_frac) * t_max_sim

    sel_k = 0
    has_gc_any = false
    gc_col = light_mode ? rgba(225, 29, 72) : rgba(244, 63, 94)

    for k in eachindex(trajectories)
        dk = trajectories[k]
        dk.has_gc && (has_gc_any = true)
        p_idx = k <= length(traj_particle_indices) ? Int(traj_particle_indices[k]) : k
        if Int32(p_idx) == selected_particle
            sel_k = k
            continue
        end
        n_draw = _time_sync_ndraw(dk.ts, t_cur)
        pcol = _particle_color(p_idx, light_mode)
        if params.show_full
            _draw_single_orbit!(
                list, cam, center, inv_span, r, dk, n_draw,
                color_by_b, pcol, 1.45f0, pcol, 3.0f0, light_mode,
            )
        end
        if params.show_gc && dk.has_gc
            _draw_single_gc!(list, cam, center, inv_span, r, dk, n_draw, gc_col)
        end
    end

    if sel_k > 0
        ds = trajectories[sel_k]
        p_idx = sel_k <= length(traj_particle_indices) ?
            Int(traj_particle_indices[sel_k]) : sel_k
        n_draw = _time_sync_ndraw(ds.ts, t_cur)
        pcol = _particle_color(p_idx, light_mode)
        head_c = color_by_b ? rgba(251, 191, 36) : pcol
        if params.show_full
            _draw_single_orbit!(
                list, cam, center, inv_span, r, ds, n_draw,
                color_by_b, pcol, 2.3f0, head_c, 4.0f0, light_mode,
            )
        end
        if params.show_gc && ds.has_gc
            _draw_single_gc!(list, cam, center, inv_span, r, ds, n_draw, gc_col)
        end
    end

    _draw_viewport_chrome!(
        list, ui, r, cam, params, d_ref.length_unit, has_gc_any,
        hud_label, legend_label, light_mode,
    )
    return nothing
end
