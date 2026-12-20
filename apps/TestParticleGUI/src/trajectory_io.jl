# Pure-Julia, zero-JLL VTK PolyData (.vtp XML & .vtk Legacy) trajectory export in SI units.

function _energy_unit_to_ev(unit::String)::Float64
    unit == "MeV" && return 1.0e6
    unit == "keV" && return 1.0e3
    unit == "eV" && return 1.0
    unit == "neV" && return 1.0e-9
    return 1.0
end

function _b_unit_to_tesla(unit::String)::Float64
    unit == "T" && return 1.0
    unit == "mT" && return 1.0e-3
    unit == "uT" && return 1.0e-6
    unit == "nT" && return 1.0e-9
    return 1.0
end

function _gc_companion_path(path::String, ext::String)::String
    stem, fext = splitext(path)
    lf = lowercase(fext)
    if lf == ".vtp" || lf == ".vtk" || isempty(fext)
        return stem * "_gc" * ext
    end
    return path * "_gc" * ext
end

function _has_exportable_gc(trajs::Vector{TrajectoryData})::Bool
    for d in trajs
        d.has_gc && !isempty(d.gc_xs) && return true
    end
    return false
end

struct _TrajectoryPolyData
    px::Vector{Float64}
    py::Vector{Float64}
    pz::Vector{Float64}
    t_s::Vector{Float64}
    vx::Vector{Float64}
    vy::Vector{Float64}
    vz::Vector{Float64}
    energy_ev::Vector{Float64}
    bmag_t::Vector{Float64}
    vert_idx::Vector{Int32}
    vert_pid::Vector{Int32}
    vert_fate::Vector{Int32}
    line_conn::Vector{Int32}
    line_off::Vector{Int32}
    line_pid::Vector{Int32}
    line_fate::Vector{Int32}
end

struct _GCPolyData
    px::Vector{Float64}
    py::Vector{Float64}
    pz::Vector{Float64}
    t_s::Vector{Float64}
    vert_idx::Vector{Int32}
    vert_pid::Vector{Int32}
    line_conn::Vector{Int32}
    line_off::Vector{Int32}
    line_pid::Vector{Int32}
end

function _collect_trajectory_geometry(
        trajs::Vector{TrajectoryData}, particle_ids::Vector{Int32},
    )::_TrajectoryPolyData
    px = Float64[]
    py = Float64[]
    pz = Float64[]
    t_s = Float64[]
    vx = Float64[]
    vy = Float64[]
    vz = Float64[]
    energy_ev = Float64[]
    bmag_t = Float64[]
    vert_idx = Int32[]
    vert_pid = Int32[]
    vert_fate = Int32[]
    line_conn = Int32[]
    line_off = Int32[]
    line_pid = Int32[]
    line_fate = Int32[]

    use_custom_pids = length(particle_ids) == length(trajs)
    @inbounds for ti in eachindex(trajs)
        d = trajs[ti]
        n = min(
            length(d.xs), length(d.ys), length(d.zs), length(d.ts),
            length(d.vxs), length(d.vys), length(d.vzs),
            length(d.energy), length(d.bmag),
        )
        n == 0 && continue
        pos_to_m = d.length_scale > 0.0 ? inv(d.length_scale) : 1.0
        e_to_ev = _energy_unit_to_ev(d.energy_unit)
        b_to_t = _b_unit_to_tesla(d.b_unit)
        pid = use_custom_pids ? particle_ids[ti] : Int32(ti)
        fate = Int32(Int8(d.exit_fate))
        base_idx = Int32(length(px))

        for j in 1:n
            push!(px, d.xs[j] * pos_to_m)
            push!(py, d.ys[j] * pos_to_m)
            push!(pz, d.zs[j] * pos_to_m)
            push!(t_s, d.ts[j])
            push!(vx, d.vxs[j])
            push!(vy, d.vys[j])
            push!(vz, d.vzs[j])
            push!(energy_ev, d.energy[j] * e_to_ev)
            push!(bmag_t, d.bmag[j] * b_to_t)
        end

        n_brk = length(d.periodic_breaks)
        seg_start = 1
        for j in 2:(n + 1)
            is_end = j > n
            is_brk = !is_end && j <= n_brk && d.periodic_breaks[j]
            if is_end || is_brk
                seg_end = j - 1
                seg_len = seg_end - seg_start + 1
                if seg_len == 1
                    push!(vert_idx, base_idx + Int32(seg_start - 1))
                    push!(vert_pid, pid)
                    push!(vert_fate, fate)
                elseif seg_len >= 2
                    for k in seg_start:seg_end
                        push!(line_conn, base_idx + Int32(k - 1))
                    end
                    push!(line_off, Int32(length(line_conn)))
                    push!(line_pid, pid)
                    push!(line_fate, fate)
                end
                seg_start = j
            end
        end
    end

    return _TrajectoryPolyData(
        px, py, pz, t_s, vx, vy, vz, energy_ev, bmag_t,
        vert_idx, vert_pid, vert_fate,
        line_conn, line_off, line_pid, line_fate,
    )
end

function _collect_gc_geometry(
        trajs::Vector{TrajectoryData}, particle_ids::Vector{Int32},
    )::_GCPolyData
    px = Float64[]
    py = Float64[]
    pz = Float64[]
    t_s = Float64[]
    vert_idx = Int32[]
    vert_pid = Int32[]
    line_conn = Int32[]
    line_off = Int32[]
    line_pid = Int32[]

    use_custom_pids = length(particle_ids) == length(trajs)
    @inbounds for ti in eachindex(trajs)
        d = trajs[ti]
        d.has_gc || continue
        n = min(length(d.gc_xs), length(d.gc_ys), length(d.gc_zs), length(d.gc_ts))
        n == 0 && continue
        pos_to_m = d.length_scale > 0.0 ? inv(d.length_scale) : 1.0
        pid = use_custom_pids ? particle_ids[ti] : Int32(ti)
        base_idx = Int32(length(px))

        for j in 1:n
            push!(px, d.gc_xs[j] * pos_to_m)
            push!(py, d.gc_ys[j] * pos_to_m)
            push!(pz, d.gc_zs[j] * pos_to_m)
            push!(t_s, d.gc_ts[j])
        end

        if n == 1
            push!(vert_idx, base_idx)
            push!(vert_pid, pid)
        else
            for k in 1:n
                push!(line_conn, base_idx + Int32(k - 1))
            end
            push!(line_off, Int32(length(line_conn)))
            push!(line_pid, pid)
        end
    end

    return _GCPolyData(px, py, pz, t_s, vert_idx, vert_pid, line_conn, line_off, line_pid)
end

function _write_ascii_f64_array(io::IO, xs::Vector{Float64})
    @inbounds for i in eachindex(xs)
        i > 1 && write(io, ' ')
        print(io, xs[i])
    end
    return nothing
end

function _write_ascii_vec3_array(
        io::IO, xs::Vector{Float64}, ys::Vector{Float64}, zs::Vector{Float64},
    )
    @inbounds for i in eachindex(xs)
        i > 1 && write(io, ' ')
        print(io, xs[i])
        write(io, ' ')
        print(io, ys[i])
        write(io, ' ')
        print(io, zs[i])
    end
    return nothing
end

function _write_ascii_i32_pair(io::IO, a::Vector{Int32}, b::Vector{Int32})
    first_item = true
    @inbounds for v in a
        first_item || write(io, ' ')
        first_item = false
        print(io, v)
    end
    @inbounds for v in b
        first_item || write(io, ' ')
        first_item = false
        print(io, v)
    end
    return nothing
end

function _write_ascii_i32_array(io::IO, xs::Vector{Int32})
    @inbounds for i in eachindex(xs)
        i > 1 && write(io, ' ')
        print(io, xs[i])
    end
    return nothing
end

function _write_ascii_seq_i32(io::IO, n::Int)
    for i in 1:n
        i > 1 && write(io, ' ')
        print(io, Int32(i))
    end
    return nothing
end

function _write_vtp_header(io::IO, npts::Int, nverts::Int, nlines::Int)
    write(io, "<?xml version=\"1.0\"?>\n")
    write(io, "<VTKFile type=\"PolyData\" version=\"0.1\"")
    write(io, " byte_order=\"LittleEndian\">\n")
    write(io, "  <PolyData>\n")
    write(
        io, "    <Piece NumberOfPoints=\"", string(npts),
        "\" NumberOfVerts=\"", string(nverts),
        "\" NumberOfLines=\"", string(nlines),
        "\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n",
    )
    return nothing
end

function _write_vtp_da_open(io::IO, dtype::String, name::String, ncomp::Int)
    write(io, "        <DataArray type=\"", dtype, "\" Name=\"", name, "\"")
    ncomp > 1 && write(io, " NumberOfComponents=\"", string(ncomp), "\"")
    write(io, " format=\"ascii\">")
    return nothing
end

function _write_vtp_topology(
        io::IO,
        px::Vector{Float64},
        py::Vector{Float64},
        pz::Vector{Float64},
        vert_idx::Vector{Int32},
        line_conn::Vector{Int32},
        line_off::Vector{Int32},
    )
    nverts = length(vert_idx)
    write(io, "      <Points>\n")
    _write_vtp_da_open(io, "Float64", "Points", 3)
    _write_ascii_vec3_array(io, px, py, pz)
    write(io, "</DataArray>\n      </Points>\n")

    write(io, "      <Verts>\n")
    _write_vtp_da_open(io, "Int32", "connectivity", 1)
    _write_ascii_i32_array(io, vert_idx)
    write(io, "</DataArray>\n")
    _write_vtp_da_open(io, "Int32", "offsets", 1)
    _write_ascii_seq_i32(io, nverts)
    write(io, "</DataArray>\n      </Verts>\n")

    write(io, "      <Lines>\n")
    _write_vtp_da_open(io, "Int32", "connectivity", 1)
    _write_ascii_i32_array(io, line_conn)
    write(io, "</DataArray>\n")
    _write_vtp_da_open(io, "Int32", "offsets", 1)
    _write_ascii_i32_array(io, line_off)
    write(io, "</DataArray>\n      </Lines>\n")

    for tag in ("Strips", "Polys")
        write(io, "      <", tag, ">\n")
        write(io, "        <DataArray type=\"Int32\" Name=\"connectivity\"")
        write(io, " format=\"ascii\"/>\n")
        write(io, "        <DataArray type=\"Int32\" Name=\"offsets\"")
        write(io, " format=\"ascii\"/>\n")
        write(io, "      </", tag, ">\n")
    end
    write(io, "    </Piece>\n  </PolyData>\n</VTKFile>\n")
    return nothing
end

function _write_vtp_polydata(path::String, poly::_TrajectoryPolyData)
    npts = length(poly.px)
    nverts = length(poly.vert_idx)
    nlines = length(poly.line_off)
    dir = dirname(abspath(path))
    isdir(dir) || mkpath(dir)
    open(path, "w") do io
        _write_vtp_header(io, npts, nverts, nlines)
        write(io, "      <PointData Scalars=\"energy_eV\" Vectors=\"velocity_m_s\">\n")
        _write_vtp_da_open(io, "Float64", "t_s", 1)
        _write_ascii_f64_array(io, poly.t_s)
        write(io, "</DataArray>\n")
        _write_vtp_da_open(io, "Float64", "velocity_m_s", 3)
        _write_ascii_vec3_array(io, poly.vx, poly.vy, poly.vz)
        write(io, "</DataArray>\n")
        _write_vtp_da_open(io, "Float64", "energy_eV", 1)
        _write_ascii_f64_array(io, poly.energy_ev)
        write(io, "</DataArray>\n")
        _write_vtp_da_open(io, "Float64", "Bmag_T", 1)
        _write_ascii_f64_array(io, poly.bmag_t)
        write(io, "</DataArray>\n      </PointData>\n")

        write(io, "      <CellData Scalars=\"particle_id\">\n")
        _write_vtp_da_open(io, "Int32", "particle_id", 1)
        _write_ascii_i32_pair(io, poly.vert_pid, poly.line_pid)
        write(io, "</DataArray>\n")
        _write_vtp_da_open(io, "Int32", "exit_fate", 1)
        _write_ascii_i32_pair(io, poly.vert_fate, poly.line_fate)
        write(io, "</DataArray>\n      </CellData>\n")

        _write_vtp_topology(
            io, poly.px, poly.py, poly.pz,
            poly.vert_idx, poly.line_conn, poly.line_off,
        )
    end
    return path
end

function _write_vtp_gc(path::String, gc::_GCPolyData)
    npts = length(gc.px)
    nverts = length(gc.vert_idx)
    nlines = length(gc.line_off)
    dir = dirname(abspath(path))
    isdir(dir) || mkpath(dir)
    open(path, "w") do io
        _write_vtp_header(io, npts, nverts, nlines)
        write(io, "      <PointData Scalars=\"t_s\">\n")
        _write_vtp_da_open(io, "Float64", "t_s", 1)
        _write_ascii_f64_array(io, gc.t_s)
        write(io, "</DataArray>\n      </PointData>\n")

        write(io, "      <CellData Scalars=\"particle_id\">\n")
        _write_vtp_da_open(io, "Int32", "particle_id", 1)
        _write_ascii_i32_pair(io, gc.vert_pid, gc.line_pid)
        write(io, "</DataArray>\n      </CellData>\n")

        _write_vtp_topology(
            io, gc.px, gc.py, gc.pz,
            gc.vert_idx, gc.line_conn, gc.line_off,
        )
    end
    return path
end

function _write_be_f64_array(io::IO, xs::Vector{Float64})
    @inbounds for v in xs
        write(io, hton(v))
    end
    return nothing
end

function _write_be_vec3_array(
        io::IO, xs::Vector{Float64}, ys::Vector{Float64}, zs::Vector{Float64},
    )
    @inbounds for i in eachindex(xs)
        write(io, hton(xs[i]))
        write(io, hton(ys[i]))
        write(io, hton(zs[i]))
    end
    return nothing
end

function _write_be_i32_pair(io::IO, a::Vector{Int32}, b::Vector{Int32})
    @inbounds for v in a
        write(io, hton(v))
    end
    @inbounds for v in b
        write(io, hton(v))
    end
    return nothing
end

function _write_be_verts_and_lines(
        io::IO, vert_idx::Vector{Int32},
        line_conn::Vector{Int32}, line_off::Vector{Int32},
    )
    nverts = length(vert_idx)
    nlines = length(line_off)
    if nverts > 0
        write(io, "\nVERTICES ", string(nverts), " ", string(2 * nverts), "\n")
        @inbounds for v in vert_idx
            write(io, hton(Int32(1)))
            write(io, hton(v))
        end
    end
    if nlines > 0
        total_ints = length(line_conn) + nlines
        write(io, "\nLINES ", string(nlines), " ", string(total_ints), "\n")
        @inbounds for k in 1:nlines
            start_k = k == 1 ? 1 : Int(line_off[k - 1]) + 1
            end_k = Int(line_off[k])
            cnt = Int32(end_k - start_k + 1)
            write(io, hton(cnt))
            for idx in start_k:end_k
                write(io, hton(line_conn[idx]))
            end
        end
    end
    return nothing
end

function _write_vtk_polydata(path::String, poly::_TrajectoryPolyData)
    npts = length(poly.px)
    nverts = length(poly.vert_idx)
    nlines = length(poly.line_off)
    ncells = nverts + nlines
    dir = dirname(abspath(path))
    isdir(dir) || mkpath(dir)
    open(path, "w") do io
        write(io, "# vtk DataFile Version 3.0\n")
        write(io, "TestParticleGUI trajectories (SI)\n")
        write(io, "BINARY\n")
        write(io, "DATASET POLYDATA\n")
        write(io, "POINTS ", string(npts), " double\n")
        _write_be_vec3_array(io, poly.px, poly.py, poly.pz)
        _write_be_verts_and_lines(io, poly.vert_idx, poly.line_conn, poly.line_off)
        if npts > 0
            write(io, "\nPOINT_DATA ", string(npts), "\n")
            write(io, "SCALARS t_s double 1\nLOOKUP_TABLE default\n")
            _write_be_f64_array(io, poly.t_s)
            write(io, "\nVECTORS velocity_m_s double\n")
            _write_be_vec3_array(io, poly.vx, poly.vy, poly.vz)
            write(io, "\nSCALARS energy_eV double 1\nLOOKUP_TABLE default\n")
            _write_be_f64_array(io, poly.energy_ev)
            write(io, "\nSCALARS Bmag_T double 1\nLOOKUP_TABLE default\n")
            _write_be_f64_array(io, poly.bmag_t)
        end
        if ncells > 0
            write(io, "\nCELL_DATA ", string(ncells), "\n")
            write(io, "SCALARS particle_id int 1\nLOOKUP_TABLE default\n")
            _write_be_i32_pair(io, poly.vert_pid, poly.line_pid)
            write(io, "\nSCALARS exit_fate int 1\nLOOKUP_TABLE default\n")
            _write_be_i32_pair(io, poly.vert_fate, poly.line_fate)
        end
        write(io, "\n")
    end
    return path
end

function _write_vtk_gc(path::String, gc::_GCPolyData)
    npts = length(gc.px)
    nverts = length(gc.vert_idx)
    nlines = length(gc.line_off)
    ncells = nverts + nlines
    dir = dirname(abspath(path))
    isdir(dir) || mkpath(dir)
    open(path, "w") do io
        write(io, "# vtk DataFile Version 3.0\n")
        write(io, "TestParticleGUI guiding-center trajectories (SI)\n")
        write(io, "BINARY\n")
        write(io, "DATASET POLYDATA\n")
        write(io, "POINTS ", string(npts), " double\n")
        _write_be_vec3_array(io, gc.px, gc.py, gc.pz)
        _write_be_verts_and_lines(io, gc.vert_idx, gc.line_conn, gc.line_off)
        if npts > 0
            write(io, "\nPOINT_DATA ", string(npts), "\n")
            write(io, "SCALARS t_s double 1\nLOOKUP_TABLE default\n")
            _write_be_f64_array(io, gc.t_s)
        end
        if ncells > 0
            write(io, "\nCELL_DATA ", string(ncells), "\n")
            write(io, "SCALARS particle_id int 1\nLOOKUP_TABLE default\n")
            _write_be_i32_pair(io, gc.vert_pid, gc.line_pid)
        end
        write(io, "\n")
    end
    return path
end

"""
    write_trajectory_vtp(path, trajs; include_gc = false, particle_ids = Int32[])

Write traced particle trajectories in VTK XML PolyData (`.vtp`, SI units) format.
When `include_gc = true` and any trajectory has guiding-center samples, also writes a
companion `<stem>_gc.vtp` file. Returns `path`.
"""
function write_trajectory_vtp(
        path::String,
        trajs::Vector{TrajectoryData};
        include_gc::Bool = false,
        particle_ids::Vector{Int32} = Int32[],
    )::String
    poly = _collect_trajectory_geometry(trajs, particle_ids)
    isempty(poly.px) && throw(ArgumentError("No trajectory points to export."))
    _write_vtp_polydata(path, poly)
    if include_gc && _has_exportable_gc(trajs)
        gc = _collect_gc_geometry(trajs, particle_ids)
        isempty(gc.px) || _write_vtp_gc(_gc_companion_path(path, ".vtp"), gc)
    end
    return path
end

function write_trajectory_vtp(
        path::String, traj::TrajectoryData; include_gc::Bool = false,
    )::String
    return write_trajectory_vtp(path, TrajectoryData[traj]; include_gc)
end

"""
    write_trajectory_vtk(path, trajs; include_gc = false, particle_ids = Int32[])

Write traced particle trajectories in VTK Legacy binary PolyData (`.vtk`, SI units) format.
When `include_gc = true` and any trajectory has guiding-center samples, also writes a
companion `<stem>_gc.vtk` file. Returns `path`.
"""
function write_trajectory_vtk(
        path::String,
        trajs::Vector{TrajectoryData};
        include_gc::Bool = false,
        particle_ids::Vector{Int32} = Int32[],
    )::String
    poly = _collect_trajectory_geometry(trajs, particle_ids)
    isempty(poly.px) && throw(ArgumentError("No trajectory points to export."))
    _write_vtk_polydata(path, poly)
    if include_gc && _has_exportable_gc(trajs)
        gc = _collect_gc_geometry(trajs, particle_ids)
        isempty(gc.px) || _write_vtk_gc(_gc_companion_path(path, ".vtk"), gc)
    end
    return path
end

function write_trajectory_vtk(
        path::String, traj::TrajectoryData; include_gc::Bool = false,
    )::String
    return write_trajectory_vtk(path, TrajectoryData[traj]; include_gc)
end

"""
    write_trajectory(path, trajs; include_gc = false, particle_ids = Int32[])

Write traced particle trajectories in SI units, selecting VTK Legacy binary for `.vtk` paths
or VTK XML PolyData (`.vtp`) otherwise.
"""
function write_trajectory(
        path::String,
        trajs::Vector{TrajectoryData};
        include_gc::Bool = false,
        particle_ids::Vector{Int32} = Int32[],
    )::String
    ext = lowercase(splitext(path)[2])
    if ext == ".vtk"
        return write_trajectory_vtk(path, trajs; include_gc, particle_ids)
    end
    return write_trajectory_vtp(path, trajs; include_gc, particle_ids)
end

function write_trajectory(
        path::String, traj::TrajectoryData; include_gc::Bool = false,
    )::String
    return write_trajectory(path, TrajectoryData[traj]; include_gc)
end
