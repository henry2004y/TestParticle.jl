# Pure-Julia, zero-JLL VTK I/O (.vtk legacy and .vti/.vtr XML) for TestParticleGUI.

const _VTX_MAX_BYTES = 512_000_000

const _VTX_B64_LUT = let t = fill(Int8(-1), 256)
    for (i, c) in enumerate(UInt8('A'):UInt8('Z'))
        t[Int(c) + 1] = Int8(i - 1)
    end
    for (i, c) in enumerate(UInt8('a'):UInt8('z'))
        t[Int(c) + 1] = Int8(i + 25)
    end
    for (i, c) in enumerate(UInt8('0'):UInt8('9'))
        t[Int(c) + 1] = Int8(i + 51)
    end
    t[Int(UInt8('+')) + 1] = Int8(62)
    t[Int(UInt8('/')) + 1] = Int8(63)
    t
end

@inline function _read_le_u32(bytes::Vector{UInt8}, off::Int)::UInt32
    return UInt32(bytes[off]) |
        (UInt32(bytes[off + 1]) << 8) |
        (UInt32(bytes[off + 2]) << 16) |
        (UInt32(bytes[off + 3]) << 24)
end

@inline function _read_be_u32(bytes::Vector{UInt8}, off::Int)::UInt32
    return (UInt32(bytes[off]) << 24) |
        (UInt32(bytes[off + 1]) << 16) |
        (UInt32(bytes[off + 2]) << 8) |
        UInt32(bytes[off + 3])
end

@inline function _read_le_u64(bytes::Vector{UInt8}, off::Int)::UInt64
    lo = UInt64(_read_le_u32(bytes, off))
    hi = UInt64(_read_le_u32(bytes, off + 4))
    return lo | (hi << 32)
end

@inline function _read_be_u64(bytes::Vector{UInt8}, off::Int)::UInt64
    hi = UInt64(_read_be_u32(bytes, off))
    lo = UInt64(_read_be_u32(bytes, off + 4))
    return (hi << 32) | lo
end

@inline function _read_le_f32(bytes::Vector{UInt8}, off::Int)::Float64
    return Float64(reinterpret(Float32, _read_le_u32(bytes, off)))
end

@inline function _read_be_f32(bytes::Vector{UInt8}, off::Int)::Float64
    return Float64(reinterpret(Float32, _read_be_u32(bytes, off)))
end

@inline function _read_le_f64(bytes::Vector{UInt8}, off::Int)::Float64
    return reinterpret(Float64, _read_le_u64(bytes, off))
end

@inline function _read_be_f64(bytes::Vector{UInt8}, off::Int)::Float64
    return reinterpret(Float64, _read_be_u64(bytes, off))
end

@inline function _read_hdr_int(
        bytes::Vector{UInt8}, off::Int, hdr_size::Int, is_be::Bool,
    )::Int
    if hdr_size == 8
        v = is_be ? _read_be_u64(bytes, off) : _read_le_u64(bytes, off)
        v > UInt64(typemax(Int)) && return -1
        return Int(v)
    end
    v = is_be ? _read_be_u32(bytes, off) : _read_le_u32(bytes, off)
    return Int(v)
end

@inline function _is_ascii_ws(b::UInt8)::Bool
    return b == UInt8(' ') || b == UInt8('\t') || b == UInt8('\r') || b == UInt8('\n')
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
        out::Vector{Float64},
        bytes::Vector{UInt8},
        pos::Int,
        count::Int;
        stop::Int = length(bytes),
    )::Tuple{Bool, Int}
    n = min(stop, length(bytes))
    idx = 1
    i = pos
    resize!(out, count)
    while idx <= count
        while i <= n && _is_ascii_ws(bytes[i])
            i += 1
        end
        i > n && return false, i
        start_i = i
        while i <= n && !_is_ascii_ws(bytes[i])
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
        out::Vector{Float64},
        bytes::Vector{UInt8},
        pos::Int,
        count::Int,
        is_f64::Bool;
        is_be::Bool = true,
    )::Tuple{Bool, Int}
    stride = is_f64 ? 8 : 4
    nbytes = count * stride
    pos + nbytes - 1 <= length(bytes) || return false, pos
    resize!(out, count)
    off = pos
    if is_f64 && is_be
        @inbounds for i in 1:count
            out[i] = _read_be_f64(bytes, off)
            off += 8
        end
    elseif is_f64
        @inbounds for i in 1:count
            out[i] = _read_le_f64(bytes, off)
            off += 8
        end
    elseif is_be
        @inbounds for i in 1:count
            out[i] = _read_be_f32(bytes, off)
            off += 4
        end
    else
        @inbounds for i in 1:count
            out[i] = _read_le_f32(bytes, off)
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
        ok, next_p = _vtk_read_floats_bin!(out, bytes, pos, count, is_f64; is_be = true)
        return ok, next_p
    end
    return _vtk_read_floats_ascii!(out, bytes, pos, count)
end

function _axis_coords(
        origin::Float64, spacing::Float64, start_idx::Int, count::Int,
    )::Vector{Float64}
    out = Vector{Float64}(undef, count)
    @inbounds for i in 1:count
        out[i] = origin + Float64(start_idx + i - 1) * spacing
    end
    return out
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
        xs = _axis_coords(origin.x, spacing.x, 0, nx)
        ys = _axis_coords(origin.y, spacing.y, 0, ny)
        zs = _axis_coords(origin.z, spacing.z, 0, nz)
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

function write_vtk(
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
    nx = length(xs); ny = length(ys); nz = length(zs)
    npts = nx * ny * nz
    (length(bx) == npts && length(by) == npts && length(bz) == npts) ||
        throw(ArgumentError("B field component lengths must equal nx*ny*nz ($npts)."))
    any_e = !isempty(ex) || !isempty(ey) || !isempty(ez)
    if any_e && !(length(ex) == npts && length(ey) == npts && length(ez) == npts)
        throw(ArgumentError("E field component lengths must equal nx*ny*nz ($npts)."))
    end
    dir = dirname(abspath(path))
    isdir(dir) || mkpath(dir)
    open(path, "w") do io
        write(io, "# vtk DataFile Version 3.0\n")
        write(io, "TestParticleGUI EM field\n")
        write(io, "BINARY\n")
        write(io, "DATASET RECTILINEAR_GRID\n")
        write(io, "DIMENSIONS $nx $ny $nz\n")
        write(io, "X_COORDINATES $nx double\n")
        for v in xs
            write(io, hton(v))
        end
        write(io, "\nY_COORDINATES $ny double\n")
        for v in ys
            write(io, hton(v))
        end
        write(io, "\nZ_COORDINATES $nz double\n")
        for v in zs
            write(io, hton(v))
        end
        write(io, "\nPOINT_DATA $npts\n")
        write(io, "VECTORS B double\n")
        @inbounds for i in 1:npts
            write(io, hton(bx[i]), hton(by[i]), hton(bz[i]))
        end
        write(io, "\n")
        if any_e
            write(io, "VECTORS E double\n")
            @inbounds for i in 1:npts
                write(io, hton(ex[i]), hton(ey[i]), hton(ez[i]))
            end
            write(io, "\n")
        end
    end
    return path
end

# --- VTK XML (.vti / .vtr) pure-Julia reader ---

function _find_subbytes(
        bytes::Vector{UInt8}, pat::Vector{UInt8}, start::Int, stop::Int,
    )::Int
    plen = length(pat)
    plen == 0 && return start
    limit = stop - plen + 1
    i = max(start, 1)
    p1 = pat[1]
    @inbounds while i <= limit
        if bytes[i] == p1
            ok = true
            for j in 2:plen
                if bytes[i + j - 1] != pat[j]
                    ok = false
                    break
                end
            end
            ok && return i
        end
        i += 1
    end
    return 0
end

function _rfind_subbytes(
        bytes::Vector{UInt8}, pat::Vector{UInt8}, start::Int, stop::Int,
    )::Int
    plen = length(pat)
    plen == 0 && return stop
    i = min(stop, length(bytes)) - plen + 1
    p1 = pat[1]
    @inbounds while i >= start
        if bytes[i] == p1
            ok = true
            for j in 2:plen
                if bytes[i + j - 1] != pat[j]
                    ok = false
                    break
                end
            end
            ok && return i
        end
        i -= 1
    end
    return 0
end

function _xml_attr(tag::String, key::String)::String
    n = ncodeunits(tag)
    klen = ncodeunits(key)
    i = 1
    @inbounds while i <= n - klen - 2
        b = codeunit(tag, i)
        if _is_ascii_ws(b)
            match_k = true
            for j in 1:klen
                if codeunit(tag, i + j) != codeunit(key, j)
                    match_k = false
                    break
                end
            end
            if match_k
                p = i + klen + 1
                while p <= n && _is_ascii_ws(codeunit(tag, p))
                    p += 1
                end
                if p <= n && codeunit(tag, p) == UInt8('=')
                    p += 1
                    while p <= n && _is_ascii_ws(codeunit(tag, p))
                        p += 1
                    end
                    if p <= n && (
                            codeunit(tag, p) == UInt8('"') ||
                                codeunit(tag, p) == UInt8('\'')
                        )
                        q = codeunit(tag, p)
                        vstart = p + 1
                        vend = vstart
                        while vend <= n && codeunit(tag, vend) != q
                            vend += 1
                        end
                        vend <= n && return String(SubString(tag, vstart, vend - 1))
                    end
                end
            end
        end
        i += 1
    end
    return ""
end

function _parse_xml_tag_name(inner::String)::String
    n = ncodeunits(inner)
    i = 1
    @inbounds while i <= n && _is_ascii_ws(codeunit(inner, i))
        i += 1
    end
    s = i
    @inbounds while i <= n && !_is_ascii_ws(codeunit(inner, i)) &&
            codeunit(inner, i) != UInt8('/')
        i += 1
    end
    s > i - 1 && return ""
    return String(SubString(inner, s, i - 1))
end

function _parse_vtx_ints6(s::String)::Tuple{Bool, NTuple{6, Int}}
    isempty(s) && return false, (0, 0, 0, 0, 0, 0)
    parts = split(strip(s))
    length(parts) == 6 || return false, (0, 0, 0, 0, 0, 0)
    vals = Int[0, 0, 0, 0, 0, 0]
    for i in 1:6
        v = tryparse(Int, parts[i])
        v === nothing && return false, (0, 0, 0, 0, 0, 0)
        vals[i] = v
    end
    return true, (vals[1], vals[2], vals[3], vals[4], vals[5], vals[6])
end

function _parse_vtx_vec3(s::String)::Tuple{Bool, Vec3}
    isempty(s) && return false, Vec3(0.0, 0.0, 0.0)
    parts = split(strip(s))
    length(parts) == 3 || return false, Vec3(0.0, 0.0, 0.0)
    x = tryparse(Float64, parts[1])
    y = tryparse(Float64, parts[2])
    z = tryparse(Float64, parts[3])
    (x === nothing || y === nothing || z === nothing) &&
        return false, Vec3(0.0, 0.0, 0.0)
    return true, Vec3(x, y, z)
end

function _b64_decode_until!(
        out::Vector{UInt8},
        bytes::Vector{UInt8},
        pos::Int,
        stop::Int,
        target::Int,
    )::Tuple{Bool, Int}
    i = pos
    q1 = Int8(-1); q2 = Int8(-1); q3 = Int8(-1); q4 = Int8(-1)
    qlen = 0
    pad = 0
    @inbounds while length(out) < target && i <= stop
        b = bytes[i]
        i += 1
        b == UInt8('<') && break
        _is_ascii_ws(b) && continue
        if b == UInt8('=')
            pad += 1
            qlen += 1
        else
            pad > 0 && return false, i
            v = _VTX_B64_LUT[Int(b) + 1]
            v < Int8(0) && return false, i
            qlen += 1
            if qlen == 1
                q1 = v
            elseif qlen == 2
                q2 = v
            elseif qlen == 3
                q3 = v
            else
                q4 = v
            end
        end
        if qlen == 4
            if pad == 0
                push!(out, UInt8((UInt32(q1) << 2) | (UInt32(q2) >> 4)))
                push!(out, UInt8(((UInt32(q2) & 0x0f) << 4) | (UInt32(q3) >> 2)))
                push!(out, UInt8(((UInt32(q3) & 0x03) << 6) | UInt32(q4)))
            elseif pad == 1
                (q1 < 0 || q2 < 0 || q3 < 0) && return false, i
                push!(out, UInt8((UInt32(q1) << 2) | (UInt32(q2) >> 4)))
                push!(out, UInt8(((UInt32(q2) & 0x0f) << 4) | (UInt32(q3) >> 2)))
            elseif pad == 2
                (q1 < 0 || q2 < 0) && return false, i
                push!(out, UInt8((UInt32(q1) << 2) | (UInt32(q2) >> 4)))
            else
                return false, i
            end
            qlen = 0
            pad = 0
        end
    end
    qlen != 0 && return false, i
    return length(out) >= target, i
end

function _is_valid_zlib_header(chunk::Vector{UInt8})::Bool
    length(chunk) < 6 && return false
    cmf = chunk[1]
    flg = chunk[2]
    (cmf & 0x0f) == 0x08 || return false
    (cmf >> 4) <= 0x07 || return false
    (flg & 0x20) == 0x00 || return false
    return ((Int(cmf) << 8) | Int(flg)) % 31 == 0
end

function _decompress_vtx_zlib(
        buf::Vector{UInt8},
        hdr_size::Int,
        nblocks::Int,
        is_be::Bool,
        expected_nbytes::Int,
    )::Tuple{Bool, String, Vector{UInt8}}
    hdr_bytes = (3 + nblocks) * hdr_size
    length(buf) >= hdr_bytes || return false, "Truncated VTK zlib header.", UInt8[]
    out = UInt8[]
    sizehint!(out, expected_nbytes)
    off = hdr_bytes + 1
    for blk in 1:nblocks
        csize = _read_hdr_int(buf, (2 + blk) * hdr_size + 1, hdr_size, is_be)
        csize < 6 && return false, "Invalid VTK zlib block size.", UInt8[]
        off + csize - 1 <= length(buf) ||
            return false, "Truncated VTK zlib block.", UInt8[]
        chunk = buf[off:(off + csize - 1)]
        _is_valid_zlib_header(chunk) ||
            return false, "Corrupt VTK zlib stream header.", UInt8[]
        decomp = inflate_zlib(chunk)
        append!(out, decomp)
        length(out) > expected_nbytes &&
            return false, "VTK zlib data exceeds expected size.", UInt8[]
        off += csize
    end
    length(out) == expected_nbytes ||
        return false, "VTK zlib decompressed length mismatch.", UInt8[]
    return true, "", out
end

function _decode_vtx_binary_stream(
        bytes::Vector{UInt8},
        pos::Int,
        stop::Int,
        hdr_size::Int,
        is_be::Bool,
        is_zlib::Bool,
        is_b64::Bool,
        expected_nbytes::Int,
    )::Tuple{Bool, String, Vector{UInt8}}
    (expected_nbytes < 0 || expected_nbytes > _VTX_MAX_BYTES) &&
        return false, "VTK array byte size exceeds limit.", UInt8[]
    if !is_b64
        avail = stop - pos + 1
        avail < hdr_size && return false, "Truncated VTK binary header.", UInt8[]
        if !is_zlib
            nbytes = _read_hdr_int(bytes, pos, hdr_size, is_be)
            nbytes == expected_nbytes ||
                return false, "VTK raw array length mismatch.", UInt8[]
            dstart = pos + hdr_size
            dstart + nbytes - 1 <= stop ||
                return false, "Truncated VTK raw array data.", UInt8[]
            return true, "", bytes[dstart:(dstart + nbytes - 1)]
        end
        nblocks = _read_hdr_int(bytes, pos, hdr_size, is_be)
        (nblocks < 1 || nblocks > 1_000_000) &&
            return false, "Invalid VTK zlib block count.", UInt8[]
        hdr_bytes = (3 + nblocks) * hdr_size
        avail < hdr_bytes && return false, "Truncated VTK zlib block header.", UInt8[]
        total_c = 0
        for blk in 1:nblocks
            cs = _read_hdr_int(bytes, pos + (2 + blk) * hdr_size, hdr_size, is_be)
            (cs < 6 || total_c + cs > _VTX_MAX_BYTES) &&
                return false, "Invalid VTK zlib compressed size.", UInt8[]
            total_c += cs
        end
        pos + hdr_bytes + total_c - 1 <= stop ||
            return false, "Truncated VTK zlib payload.", UInt8[]
        buf = bytes[pos:(pos + hdr_bytes + total_c - 1)]
        return _decompress_vtx_zlib(buf, hdr_size, nblocks, is_be, expected_nbytes)
    end

    buf = UInt8[]
    ok, cur = _b64_decode_until!(buf, bytes, pos, stop, hdr_size)
    ok || return false, "Invalid or truncated VTK base64 header.", UInt8[]
    if !is_zlib
        nbytes = _read_hdr_int(buf, 1, hdr_size, is_be)
        nbytes == expected_nbytes ||
            return false, "VTK base64 array length mismatch.", UInt8[]
        ok2, _ = _b64_decode_until!(buf, bytes, cur, stop, hdr_size + nbytes)
        ok2 || return false, "Truncated VTK base64 payload.", UInt8[]
        return true, "", buf[(hdr_size + 1):(hdr_size + nbytes)]
    end
    nblocks = _read_hdr_int(buf, 1, hdr_size, is_be)
    (nblocks < 1 || nblocks > 1_000_000) &&
        return false, "Invalid VTK zlib block count.", UInt8[]
    hdr_bytes = (3 + nblocks) * hdr_size
    ok2, cur2 = _b64_decode_until!(buf, bytes, cur, stop, hdr_bytes)
    ok2 || return false, "Truncated VTK base64 zlib header.", UInt8[]
    total_c = 0
    for blk in 1:nblocks
        cs = _read_hdr_int(buf, (2 + blk) * hdr_size + 1, hdr_size, is_be)
        (cs < 6 || total_c + cs > _VTX_MAX_BYTES) &&
            return false, "Invalid VTK zlib compressed size.", UInt8[]
        total_c += cs
    end
    ok3, _ = _b64_decode_until!(buf, bytes, cur2, stop, hdr_bytes + total_c)
    ok3 || return false, "Truncated VTK base64 zlib payload.", UInt8[]
    return _decompress_vtx_zlib(buf, hdr_size, nblocks, is_be, expected_nbytes)
end

function _read_vtx_floats(
        bytes::Vector{UInt8},
        inline_pos::Int,
        xml_end::Int,
        app_bytes::Vector{UInt8},
        app_start::Int,
        app_end::Int,
        app_is_raw::Bool,
        has_appended::Bool,
        fmt::String,
        offset_str::String,
        dtype::String,
        count::Int,
        hdr_size::Int,
        is_be::Bool,
        is_zlib::Bool,
    )::Tuple{Bool, String, Vector{Float64}}
    (dtype == "Float64" || dtype == "Float32") ||
        return false, "VTK DataArray type must be Float32 or Float64.", Float64[]
    is_f64 = dtype == "Float64"
    elem_size = is_f64 ? 8 : 4
    expected_nbytes = count * elem_size
    out = Float64[]

    if fmt == "ascii"
        next_lt = inline_pos
        while next_lt <= xml_end && bytes[next_lt] != UInt8('<')
            next_lt += 1
        end
        ok, _ = _vtk_read_floats_ascii!(
            out, bytes, inline_pos, count; stop = next_lt - 1,
        )
        ok || return false, "Failed reading VTK XML ASCII DataArray.", Float64[]
        return true, "", out
    elseif fmt == "binary"
        next_lt = inline_pos
        while next_lt <= xml_end && bytes[next_lt] != UInt8('<')
            next_lt += 1
        end
        ok, err, payload = _decode_vtx_binary_stream(
            bytes, inline_pos, next_lt - 1, hdr_size, is_be, is_zlib, true,
            expected_nbytes,
        )
        ok || return false, err, Float64[]
        ok2, _ = _vtk_read_floats_bin!(out, payload, 1, count, is_f64; is_be = is_be)
        ok2 || return false, "VTK XML binary float decode failed.", Float64[]
        return true, "", out
    elseif fmt == "appended"
        has_appended || return false, "VTK XML missing AppendedData.", Float64[]
        off_val = tryparse(Int, strip(offset_str))
        (off_val === nothing || off_val < 0) &&
            return false, "Invalid VTK XML appended offset.", Float64[]
        base_pos = app_start + off_val
        base_pos <= app_end ||
            return false, "VTK XML appended offset out of bounds.", Float64[]
        ok, err, payload = _decode_vtx_binary_stream(
            app_bytes, base_pos, app_end, hdr_size, is_be, is_zlib, !app_is_raw,
            expected_nbytes,
        )
        ok || return false, err, Float64[]
        ok2, _ = _vtk_read_floats_bin!(out, payload, 1, count, is_f64; is_be = is_be)
        ok2 || return false, "VTK XML appended float decode failed.", Float64[]
        return true, "", out
    end
    return false, "Unsupported VTK XML DataArray format '$fmt'.", Float64[]
end

function _vtx_find_tag_end(bytes::Vector{UInt8}, start::Int, stop::Int)::Int
    i = start
    quote_b = UInt8(0)
    @inbounds while i <= stop
        b = bytes[i]
        if quote_b != UInt8(0)
            b == quote_b && (quote_b = UInt8(0))
        elseif b == UInt8('"') || b == UInt8('\'')
            quote_b = b
        elseif b == UInt8('>')
            return i
        end
        i += 1
    end
    return 0
end

function _load_vtx_bytes(bytes::Vector{UInt8}, fname::String, order::Int)::FieldModel
    n = length(bytes)
    n == 0 && return _error_field_bundle(Int32(FIELD_FILE), "Empty VTK XML file.")

    app_pat = Vector{UInt8}(codeunits("<AppendedData"))
    end_app_pat = Vector{UInt8}(codeunits("</AppendedData>"))
    cmt_end_pat = Vector{UInt8}(codeunits("-->"))

    app_tag = _find_subbytes(bytes, app_pat, 1, n)
    has_appended = false
    app_is_raw = false
    app_start = 1
    app_end = 0
    xml_end = n

    if app_tag > 0
        gt = _vtx_find_tag_end(bytes, app_tag + length(app_pat), n)
        gt == 0 &&
            return _error_field_bundle(Int32(FIELD_FILE), "Malformed AppendedData tag.")
        app_hdr = String(bytes[app_tag:gt])
        enc = lowercase(_xml_attr(app_hdr, "encoding"))
        app_is_raw = enc == "raw"
        u = gt + 1
        while u <= n && bytes[u] != UInt8('_')
            u += 1
        end
        u <= n ||
            return _error_field_bundle(Int32(FIELD_FILE), "AppendedData missing '_'.")
        close_pos = _rfind_subbytes(bytes, end_app_pat, u + 1, n)
        close_pos > u ||
            return _error_field_bundle(Int32(FIELD_FILE), "Missing </AppendedData>.")
        app_start = u + 1
        app_end = close_pos - 1
        has_appended = true
        xml_end = app_tag - 1
    end

    sec_none = Int32(0)
    sec_coords = Int32(1)
    sec_pdata = Int32(2)
    sec_skip = Int32(3)
    section = sec_none

    seen_vtk = false
    is_imagedata = false
    is_be = false
    hdr_size = 4
    is_zlib = false
    has_extent = false
    ext = (0, 0, 0, 0, 0, 0)
    origin = Vec3(0.0, 0.0, 0.0)
    spacing = Vec3(1.0, 1.0, 1.0)
    has_origin = false
    has_spacing = false

    coord_idx = 0
    xs = Float64[]; ys = Float64[]; zs = Float64[]
    got_x = false; got_y = false; got_z = false
    bx = Float64[]; by = Float64[]; bz = Float64[]
    ex = Float64[]; ey = Float64[]; ez = Float64[]
    fb_bx = Float64[]; fb_by = Float64[]; fb_bz = Float64[]
    has_b = false; has_e = false; has_fb = false
    bx_s = Float64[]; by_s = Float64[]; bz_s = Float64[]
    ex_s = Float64[]; ey_s = Float64[]; ez_s = Float64[]

    pos = 1
    while pos <= xml_end
        while pos <= xml_end && bytes[pos] != UInt8('<')
            pos += 1
        end
        pos > xml_end && break
        if pos + 3 <= xml_end && bytes[pos + 1] == UInt8('!') &&
                bytes[pos + 2] == UInt8('-') && bytes[pos + 3] == UInt8('-')
            cend = _find_subbytes(bytes, cmt_end_pat, pos + 4, xml_end)
            cend == 0 && break
            pos = cend + 3
            continue
        end
        gt = _vtx_find_tag_end(bytes, pos + 1, xml_end)
        gt == 0 &&
            return _error_field_bundle(Int32(FIELD_FILE), "Unterminated XML tag.")
        next_pos = gt + 1
        if pos + 1 <= xml_end &&
                (bytes[pos + 1] == UInt8('?') || bytes[pos + 1] == UInt8('!'))
            pos = next_pos
            continue
        end
        raw_tag = String(bytes[pos:gt])
        inner = String(bytes[(pos + 1):(gt - 1)])
        pos = next_pos

        if startswith(lstrip(inner), '/')
            cname = _parse_xml_tag_name(String(lstrip(inner)[2:end]))
            if cname == "Coordinates" || cname == "PointData" ||
                    cname == "CellData" || cname == "FieldData"
                section = sec_none
            end
            continue
        end

        self_close = endswith(rstrip(inner), '/')
        tname = _parse_xml_tag_name(inner)

        if tname == "VTKFile"
            seen_vtk = true
            ftype = _xml_attr(raw_tag, "type")
            if ftype == "ImageData"
                is_imagedata = true
            elseif ftype == "RectilinearGrid"
                is_imagedata = false
            else
                return _error_field_bundle(
                    Int32(FIELD_FILE),
                    "Unsupported VTK XML type '$ftype' (need ImageData/RectilinearGrid).",
                )
            end
            bo = _xml_attr(raw_tag, "byte_order")
            is_be = bo == "BigEndian"
            ht = _xml_attr(raw_tag, "header_type")
            hdr_size = ht == "UInt64" ? 8 : 4
            comp = _xml_attr(raw_tag, "compressor")
            if isempty(comp)
                is_zlib = false
            elseif comp == "vtkZLibDataCompressor"
                is_zlib = true
            else
                return _error_field_bundle(
                    Int32(FIELD_FILE), "Unsupported VTK compressor '$comp'.",
                )
            end
        elseif tname == "ImageData" || tname == "RectilinearGrid"
            ok_e, wext = _parse_vtx_ints6(_xml_attr(raw_tag, "WholeExtent"))
            if ok_e
                ext = wext
                has_extent = true
            end
            if tname == "ImageData"
                ok_o, ov = _parse_vtx_vec3(_xml_attr(raw_tag, "Origin"))
                ok_o && (origin = ov; has_origin = true)
                ok_s, sv = _parse_vtx_vec3(_xml_attr(raw_tag, "Spacing"))
                ok_s && (spacing = sv; has_spacing = true)
            end
        elseif tname == "Piece"
            ok_p, pext = _parse_vtx_ints6(_xml_attr(raw_tag, "Extent"))
            if ok_p
                ext = pext
                has_extent = true
            end
        elseif tname == "Coordinates"
            self_close || (section = sec_coords)
        elseif tname == "PointData"
            self_close || (section = sec_pdata)
        elseif tname == "CellData" || tname == "FieldData"
            self_close || (section = sec_skip)
        elseif tname == "DataArray" && (section == sec_coords || section == sec_pdata)
            seen_vtk && has_extent || return _error_field_bundle(
                Int32(FIELD_FILE), "VTK XML DataArray before Extent.",
            )
            nx = ext[2] - ext[1] + 1
            ny = ext[4] - ext[3] + 1
            nz = ext[6] - ext[5] + 1
            if nx < 1 || ny < 1 || nz < 1 || nx * ny * nz > 64_000_000
                return _error_field_bundle(
                    Int32(FIELD_FILE), "Invalid VTK XML grid dimensions.",
                )
            end
            npts = nx * ny * nz
            fmt = lowercase(_xml_attr(raw_tag, "format"))
            dtype = _xml_attr(raw_tag, "type")
            aname = _xml_attr(raw_tag, "Name")
            nc_str = _xml_attr(raw_tag, "NumberOfComponents")
            ncomp = isempty(nc_str) ? 1 : something(tryparse(Int, nc_str), 0)
            off_str = _xml_attr(raw_tag, "offset")

            if section == sec_coords
                ncomp == 1 || return _error_field_bundle(
                    Int32(FIELD_FILE), "Coordinate DataArray must have 1 component.",
                )
                coord_idx += 1
                cnt = coord_idx == 1 ? nx :
                    (coord_idx == 2 ? ny : (coord_idx == 3 ? nz : 0))
                cnt == 0 && continue
                ok, err, vals = _read_vtx_floats(
                    bytes, pos, xml_end, bytes, app_start, app_end, app_is_raw,
                    has_appended, fmt, off_str, dtype, cnt, hdr_size, is_be, is_zlib,
                )
                ok || return _error_field_bundle(Int32(FIELD_FILE), err)
                if coord_idx == 1
                    xs = vals; got_x = true
                elseif coord_idx == 2
                    ys = vals; got_y = true
                elseif coord_idx == 3
                    zs = vals; got_z = true
                end
            else
                lname = lowercase(strip(aname))
                want_vec = ncomp == 3 && (dtype == "Float64" || dtype == "Float32") &&
                    (
                    lname == "b" || lname == "bfield" ||
                        lname == "e" || lname == "efield" || (!has_b && !has_fb)
                )
                want_sca = ncomp == 1 && (
                    lname == "bx" || lname == "by" || lname == "bz" ||
                        lname == "ex" || lname == "ey" || lname == "ez"
                )
                (want_vec || want_sca) || continue

                ok, err, vals = _read_vtx_floats(
                    bytes, pos, xml_end, bytes, app_start, app_end, app_is_raw,
                    has_appended, fmt, off_str, dtype, ncomp * npts,
                    hdr_size, is_be, is_zlib,
                )
                ok || return _error_field_bundle(Int32(FIELD_FILE), err)

                if ncomp == 3
                    vx = Vector{Float64}(undef, npts)
                    vy = Vector{Float64}(undef, npts)
                    vz = Vector{Float64}(undef, npts)
                    @inbounds for i in 1:npts
                        j = 3 * (i - 1)
                        vx[i] = vals[j + 1]; vy[i] = vals[j + 2]; vz[i] = vals[j + 3]
                    end
                    if lname == "b" || lname == "bfield"
                        bx = vx; by = vy; bz = vz; has_b = true
                    elseif lname == "e" || lname == "efield"
                        ex = vx; ey = vy; ez = vz; has_e = true
                    elseif !has_fb
                        fb_bx = vx; fb_by = vy; fb_bz = vz; has_fb = true
                    end
                else
                    lname == "bx" && (bx_s = vals)
                    lname == "by" && (by_s = vals)
                    lname == "bz" && (bz_s = vals)
                    lname == "ex" && (ex_s = vals)
                    lname == "ey" && (ey_s = vals)
                    lname == "ez" && (ez_s = vals)
                end
            end
        end
    end

    seen_vtk && has_extent ||
        return _error_field_bundle(Int32(FIELD_FILE), "Invalid VTK XML header/extent.")
    nx = ext[2] - ext[1] + 1
    ny = ext[4] - ext[3] + 1
    nz = ext[6] - ext[5] + 1
    if is_imagedata
        (has_origin && has_spacing) || return _error_field_bundle(
            Int32(FIELD_FILE), "ImageData missing Origin or Spacing.",
        )
        xs = _axis_coords(origin.x, spacing.x, ext[1], nx)
        ys = _axis_coords(origin.y, spacing.y, ext[3], ny)
        zs = _axis_coords(origin.z, spacing.z, ext[5], nz)
    else
        (got_x && got_y && got_z) || return _error_field_bundle(
            Int32(FIELD_FILE), "RectilinearGrid missing Coordinates.",
        )
    end

    if !has_b
        if !isempty(bx_s) && !isempty(by_s) && !isempty(bz_s)
            bx = bx_s; by = by_s; bz = bz_s; has_b = true
        elseif has_fb
            bx = fb_bx; by = fb_by; bz = fb_bz; has_b = true
        end
    end
    has_b || return _error_field_bundle(Int32(FIELD_FILE), "VTK XML missing B field data.")
    if !has_e && !isempty(ex_s) && !isempty(ey_s) && !isempty(ez_s)
        ex = ex_s; ey = ey_s; ez = ez_s; has_e = true
    end
    return _grid_field_bundle(fname, xs, ys, zs, bx, by, bz, ex, ey, ez, has_e, order)
end
