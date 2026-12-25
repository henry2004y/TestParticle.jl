# Trim-safe binary serialization (TPFA1) for pre-baked Strata SDF font atlases.

const BAKED_ATLAS_MAGIC = UInt8['T', 'P', 'F', 'A', '1']
const BAKED_ATLAS_FILENAME = "strata_atlas.tpfa"
const BAKED_ATLAS_MAX_PIXELS = Int64(64 * 1024 * 1024)
const PHYSICS_EXTRA_CHARSET = "₀₁₂ρ⊥∥"

@inline function _tpfa_write_u8(io::IO, v::UInt8)::Nothing
    write(io, v)
    return nothing
end

@inline function _tpfa_write_i32(io::IO, v::Int32)::Nothing
    write(io, htol(v))
    return nothing
end

@inline function _tpfa_write_u32(io::IO, v::UInt32)::Nothing
    write(io, htol(v))
    return nothing
end

@inline function _tpfa_write_f32(io::IO, v::Float32)::Nothing
    write(io, htol(reinterpret(UInt32, v)))
    return nothing
end

function _tpfa_write_metric(io::IO, m::GlyphMetric)::Nothing
    _tpfa_write_f32(io, m.u0)
    _tpfa_write_f32(io, m.v0)
    _tpfa_write_f32(io, m.u1)
    _tpfa_write_f32(io, m.v1)
    _tpfa_write_i32(io, m.px)
    _tpfa_write_i32(io, m.py)
    _tpfa_write_i32(io, m.pw)
    _tpfa_write_i32(io, m.ph)
    _tpfa_write_f32(io, m.bearing_x)
    _tpfa_write_f32(io, m.bearing_y)
    _tpfa_write_f32(io, m.advance)
    _tpfa_write_u8(io, m.valid ? 0x01 : 0x00)
    return nothing
end

function _tpfa_read_u8(buf::Vector{UInt8}, pos::Int)::Tuple{Bool, UInt8, Int}
    pos > length(buf) && return false, 0x00, pos
    return true, @inbounds(buf[pos]), pos + 1
end

function _tpfa_read_u32(buf::Vector{UInt8}, pos::Int)::Tuple{Bool, UInt32, Int}
    pos + 3 > length(buf) && return false, UInt32(0), pos
    @inbounds begin
        v = UInt32(buf[pos]) |
            (UInt32(buf[pos + 1]) << 8) |
            (UInt32(buf[pos + 2]) << 16) |
            (UInt32(buf[pos + 3]) << 24)
    end
    return true, v, pos + 4
end

function _tpfa_read_i32(buf::Vector{UInt8}, pos::Int)::Tuple{Bool, Int32, Int}
    ok, u, npos = _tpfa_read_u32(buf, pos)
    return ok, reinterpret(Int32, u), npos
end

function _tpfa_read_f32(buf::Vector{UInt8}, pos::Int)::Tuple{Bool, Float32, Int}
    ok, u, npos = _tpfa_read_u32(buf, pos)
    return ok, reinterpret(Float32, u), npos
end

function _tpfa_read_metric(buf::Vector{UInt8}, pos::Int)::Tuple{Bool, GlyphMetric, Int}
    ok, u0, pos = _tpfa_read_f32(buf, pos)
    ok || return false, _empty_tpfa_metric(), pos
    ok, v0, pos = _tpfa_read_f32(buf, pos)
    ok || return false, _empty_tpfa_metric(), pos
    ok, u1, pos = _tpfa_read_f32(buf, pos)
    ok || return false, _empty_tpfa_metric(), pos
    ok, v1, pos = _tpfa_read_f32(buf, pos)
    ok || return false, _empty_tpfa_metric(), pos
    ok, px, pos = _tpfa_read_i32(buf, pos)
    ok || return false, _empty_tpfa_metric(), pos
    ok, py, pos = _tpfa_read_i32(buf, pos)
    ok || return false, _empty_tpfa_metric(), pos
    ok, pw, pos = _tpfa_read_i32(buf, pos)
    ok || return false, _empty_tpfa_metric(), pos
    ok, ph, pos = _tpfa_read_i32(buf, pos)
    ok || return false, _empty_tpfa_metric(), pos
    ok, bx, pos = _tpfa_read_f32(buf, pos)
    ok || return false, _empty_tpfa_metric(), pos
    ok, by, pos = _tpfa_read_f32(buf, pos)
    ok || return false, _empty_tpfa_metric(), pos
    ok, adv, pos = _tpfa_read_f32(buf, pos)
    ok || return false, _empty_tpfa_metric(), pos
    ok, vf, pos = _tpfa_read_u8(buf, pos)
    ok || return false, _empty_tpfa_metric(), pos
    m = GlyphMetric(
        u0, v0, u1, v1, px, py, pw, ph, bx, by, adv,
        vf != 0x00, 0x00, 0x00, 0x00,
    )
    return true, m, pos
end

@inline function _empty_tpfa_metric()::GlyphMetric
    return GlyphMetric(
        0.0f0, 0.0f0, 0.0f0, 0.0f0,
        Int32(0), Int32(0), Int32(0), Int32(0),
        0.0f0, 0.0f0, 0.0f0,
        false, 0x00, 0x00, 0x00,
    )
end

function write_baked_atlas(
        path::String, meta::AtlasMetadata, pixels::Vector{UInt8},
    )::String
    npix = Int64(meta.width) * Int64(meta.height)
    if meta.width <= Int32(0) || meta.height <= Int32(0) ||
            npix != Int64(length(pixels)) || npix > BAKED_ATLAS_MAX_PIXELS
        throw(ArgumentError("Invalid baked atlas dimensions or pixel buffer size."))
    end
    parent = dirname(abspath(path))
    isdir(parent) || mkpath(parent)
    tmp = path * "." * string(getpid()) * ".tmp"
    flags = (meta.mono_loaded ? 0x01 : 0x00) | (meta.bold_loaded ? 0x02 : 0x00)
    try
        open(tmp, "w") do io
            write(io, BAKED_ATLAS_MAGIC)
            _tpfa_write_i32(io, meta.width)
            _tpfa_write_i32(io, meta.height)
            _tpfa_write_f32(io, meta.base_px)
            _tpfa_write_f32(io, meta.spread_px)
            _tpfa_write_f32(io, meta.ascent)
            _tpfa_write_f32(io, meta.line_height)
            _tpfa_write_u8(io, flags)
            _tpfa_write_u32(io, UInt32(length(meta.metrics)))
            _tpfa_write_u32(io, UInt32(length(meta.extra)))
            _tpfa_write_u32(io, UInt32(length(pixels)))
            for m in meta.metrics
                _tpfa_write_metric(io, m)
            end
            for (k, m) in meta.extra
                _tpfa_write_u32(io, k.cp)
                _tpfa_write_u8(io, k.slot)
                _tpfa_write_metric(io, m)
            end
            write(io, pixels)
        end
        mv(tmp, path; force = true)
    catch
        if isfile(tmp)
            try
                rm(tmp; force = true)
            catch
            end
        end
        rethrow()
    end
    return path
end

function read_baked_atlas(path::String)::SDFFontAtlas
    isfile(path) || return empty_sdf_atlas()
    raw = try
        read(path)
    catch
        return empty_sdf_atlas()
    end
    length(raw) < 42 && return empty_sdf_atlas()
    @inbounds for i in 1:5
        raw[i] == BAKED_ATLAS_MAGIC[i] || return empty_sdf_atlas()
    end
    pos = 6
    ok, width, pos = _tpfa_read_i32(raw, pos)
    ok || return empty_sdf_atlas()
    ok, height, pos = _tpfa_read_i32(raw, pos)
    ok || return empty_sdf_atlas()
    ok, base_px, pos = _tpfa_read_f32(raw, pos)
    ok || return empty_sdf_atlas()
    ok, spread_px, pos = _tpfa_read_f32(raw, pos)
    ok || return empty_sdf_atlas()
    ok, ascent, pos = _tpfa_read_f32(raw, pos)
    ok || return empty_sdf_atlas()
    ok, line_height, pos = _tpfa_read_f32(raw, pos)
    ok || return empty_sdf_atlas()
    ok, flags, pos = _tpfa_read_u8(raw, pos)
    ok || return empty_sdf_atlas()
    ok, n_metrics, pos = _tpfa_read_u32(raw, pos)
    ok || return empty_sdf_atlas()
    ok, n_extra, pos = _tpfa_read_u32(raw, pos)
    ok || return empty_sdf_atlas()
    ok, n_pixels, pos = _tpfa_read_u32(raw, pos)
    ok || return empty_sdf_atlas()

    npix = Int64(width) * Int64(height)
    if width <= Int32(0) || height <= Int32(0) ||
            npix != Int64(n_pixels) || npix > BAKED_ATLAS_MAX_PIXELS ||
            n_metrics > UInt32(4096) || n_extra > UInt32(1024)
        return empty_sdf_atlas()
    end

    metrics = Vector{GlyphMetric}(undef, Int(n_metrics))
    for i in 1:Int(n_metrics)
        ok, m, pos = _tpfa_read_metric(raw, pos)
        ok || return empty_sdf_atlas()
        @inbounds metrics[i] = m
    end

    extra = Vector{Tuple{GlyphKey, GlyphMetric}}(undef, Int(n_extra))
    for i in 1:Int(n_extra)
        ok, cp, pos = _tpfa_read_u32(raw, pos)
        ok || return empty_sdf_atlas()
        ok, slot, pos = _tpfa_read_u8(raw, pos)
        ok || return empty_sdf_atlas()
        ok, m, pos = _tpfa_read_metric(raw, pos)
        ok || return empty_sdf_atlas()
        @inbounds extra[i] = (GlyphKey(cp, slot, 0x00, 0x00, 0x00), m)
    end

    pos + Int(n_pixels) - 1 != length(raw) && return empty_sdf_atlas()
    pixels = Vector{UInt8}(undef, Int(n_pixels))
    copyto!(pixels, 1, raw, pos, Int(n_pixels))

    mono_loaded = (flags & 0x01) != 0x00
    bold_loaded = (flags & 0x02) != 0x00
    meta = AtlasMetadata(
        width, height, base_px, spread_px, ascent, line_height,
        mono_loaded, bold_loaded, metrics, extra,
    )
    return try
        load_atlas(meta, pixels)
    catch
        empty_sdf_atlas()
    end
end

function _default_fallback_font_path()::String
    cand1 = joinpath(dirname(Sys.BINDIR), "assets", "fonts", "DejaVuSans.ttf")
    isfile(cand1) && return cand1
    cand2 = joinpath(@__DIR__, "..", "assets", "fonts", "DejaVuSans.ttf")
    isfile(cand2) && return cand2
    if Sys.iswindows()
        for p in (
                "C:\\Windows\\Fonts\\seguisym.ttf",
                "C:\\Windows\\Fonts\\arialuni.ttf",
            )
            isfile(p) && return p
        end
    elseif Sys.isapple()
        p = "/System/Library/Fonts/Supplemental/Arial Unicode.ttf"
        isfile(p) && return p
    else
        p = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
        isfile(p) && return p
    end
    return ""
end
