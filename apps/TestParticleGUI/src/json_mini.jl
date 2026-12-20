# Pure-Julia, zero-dependency, --trim=safe RFC 8259 JSON codec and Base64 encoder.

@enum JsonKind::UInt8 begin
    J_NULL = 0x00
    J_BOOL = 0x01
    J_NUM = 0x02
    J_STR = 0x03
    J_ARR = 0x04
    J_OBJ = 0x05
end

struct JsonVal
    kind::JsonKind
    b::Bool
    n::Float64
    i::Int64
    is_int::Bool
    s::String
    arr::Vector{JsonVal}
    obj_keys::Vector{String}
    obj_vals::Vector{JsonVal}
end

const _EMPTY_JARR = JsonVal[]
const _EMPTY_STRS = String[]

@inline function j_null()::JsonVal
    return JsonVal(J_NULL, false, 0.0, Int64(0), false, "", _EMPTY_JARR, _EMPTY_STRS, _EMPTY_JARR)
end

@inline function j_bool(b::Bool)::JsonVal
    return JsonVal(J_BOOL, b, 0.0, Int64(0), false, "", _EMPTY_JARR, _EMPTY_STRS, _EMPTY_JARR)
end

@inline function j_int(i::Integer)::JsonVal
    iv = Int64(i)
    return JsonVal(
        J_NUM, false, Float64(iv), iv, true, "", _EMPTY_JARR, _EMPTY_STRS, _EMPTY_JARR,
    )
end

@inline function j_num(x::Real)::JsonVal
    fx = Float64(x)
    isfinite(fx) || return j_null()
    return JsonVal(
        J_NUM, false, fx, Int64(0), false, "", _EMPTY_JARR, _EMPTY_STRS, _EMPTY_JARR,
    )
end

@inline function j_str(s::AbstractString)::JsonVal
    return JsonVal(
        J_STR, false, 0.0, Int64(0), false, String(s), _EMPTY_JARR, _EMPTY_STRS, _EMPTY_JARR,
    )
end

@inline function j_arr(vs::Vector{JsonVal} = JsonVal[])::JsonVal
    return JsonVal(J_ARR, false, 0.0, Int64(0), false, "", vs, _EMPTY_STRS, _EMPTY_JARR)
end

@inline function j_obj()::JsonVal
    return JsonVal(
        J_OBJ, false, 0.0, Int64(0), false, "", _EMPTY_JARR, String[], JsonVal[],
    )
end

function j_set!(obj::JsonVal, key::String, val::JsonVal)::JsonVal
    obj.kind == J_OBJ || error("j_set! requires a J_OBJ")
    @inbounds for idx in eachindex(obj.obj_keys)
        if obj.obj_keys[idx] == key
            obj.obj_vals[idx] = val
            return obj
        end
    end
    push!(obj.obj_keys, key)
    push!(obj.obj_vals, val)
    return obj
end

function j_obj(pairs::Pair{String, JsonVal}...)::JsonVal
    o = j_obj()
    for (k, v) in pairs
        j_set!(o, k, v)
    end
    return o
end

function j_find_key(obj::JsonVal, key::String)::Int
    obj.kind == J_OBJ || return 0
    @inbounds for idx in eachindex(obj.obj_keys)
        obj.obj_keys[idx] == key && return idx
    end
    return 0
end

@inline j_has(obj::JsonVal, key::String)::Bool = j_find_key(obj, key) > 0

function j_get(obj::JsonVal, key::String)::JsonVal
    idx = j_find_key(obj, key)
    return idx > 0 ? (@inbounds obj.obj_vals[idx]) : j_null()
end

function j_str_field(obj::JsonVal, key::String, default::String = "")::String
    v = j_get(obj, key)
    return v.kind == J_STR ? v.s : default
end

function j_bool_field(obj::JsonVal, key::String, default::Bool = false)::Bool
    v = j_get(obj, key)
    return v.kind == J_BOOL ? v.b : default
end

function j_f64_field(obj::JsonVal, key::String, default::Float64 = 0.0)::Float64
    v = j_get(obj, key)
    return (v.kind == J_NUM && isfinite(v.n)) ? v.n : default
end

function j_i64_field(obj::JsonVal, key::String, default::Int64 = Int64(0))::Int64
    v = j_get(obj, key)
    v.kind == J_NUM || return default
    if v.is_int
        return v.i
    elseif isfinite(v.n) && v.n >= -9.0e18 && v.n <= 9.0e18
        return round(Int64, v.n)
    end
    return default
end

function j_vec3_field(
        obj::JsonVal, key::String, default::Vec3 = Vec3(0.0, 0.0, 0.0),
    )::Tuple{Bool, Vec3}
    v = j_get(obj, key)
    if v.kind != J_ARR || length(v.arr) != 3
        return false, default
    end
    a = v.arr
    if a[1].kind != J_NUM || a[2].kind != J_NUM || a[3].kind != J_NUM
        return false, default
    end
    x, y, z = a[1].n, a[2].n, a[3].n
    if !(isfinite(x) && isfinite(y) && isfinite(z))
        return false, default
    end
    return true, Vec3(x, y, z)
end

function _j_write_escaped_str!(io::IOBuffer, s::String)::Nothing
    write(io, UInt8('"'))
    n = ncodeunits(s)
    @inbounds for i in 1:n
        b = codeunit(s, i)
        if b == UInt8('"')
            write(io, "\\\"")
        elseif b == UInt8('\\')
            write(io, "\\\\")
        elseif b == UInt8('\b')
            write(io, "\\b")
        elseif b == UInt8('\f')
            write(io, "\\f")
        elseif b == UInt8('\n')
            write(io, "\\n")
        elseif b == UInt8('\r')
            write(io, "\\r")
        elseif b == UInt8('\t')
            write(io, "\\t")
        elseif b < 0x20
            hi = (b >> 4) & 0x0f
            lo = b & 0x0f
            hex_hi = hi < 10 ? UInt8('0') + hi : UInt8('a') + (hi - 0x0a)
            hex_lo = lo < 10 ? UInt8('0') + lo : UInt8('a') + (lo - 0x0a)
            write(io, "\\u00")
            write(io, hex_hi)
            write(io, hex_lo)
        else
            write(io, b)
        end
    end
    write(io, UInt8('"'))
    return nothing
end

function json_write!(io::IOBuffer, v::JsonVal)::Nothing
    k = v.kind
    if k == J_NULL
        write(io, "null")
    elseif k == J_BOOL
        write(io, v.b ? "true" : "false")
    elseif k == J_NUM
        if v.is_int
            print(io, v.i)
        elseif isfinite(v.n)
            print(io, v.n)
        else
            write(io, "null")
        end
    elseif k == J_STR
        _j_write_escaped_str!(io, v.s)
    elseif k == J_ARR
        write(io, UInt8('['))
        @inbounds for idx in eachindex(v.arr)
            idx > 1 && write(io, UInt8(','))
            json_write!(io, v.arr[idx])
        end
        write(io, UInt8(']'))
    else
        write(io, UInt8('{'))
        @inbounds for idx in eachindex(v.obj_keys)
            idx > 1 && write(io, UInt8(','))
            _j_write_escaped_str!(io, v.obj_keys[idx])
            write(io, UInt8(':'))
            json_write!(io, v.obj_vals[idx])
        end
        write(io, UInt8('}'))
    end
    return nothing
end

function json_string(v::JsonVal)::String
    io = IOBuffer()
    json_write!(io, v)
    return String(take!(io))
end

mutable struct _JsonParser
    s::String
    pos::Int
    len::Int
    depth::Int
    err::String
end

@inline function _jp_skip_ws!(p::_JsonParser)::Nothing
    @inbounds while p.pos <= p.len
        b = codeunit(p.s, p.pos)
        if b == UInt8(' ') || b == UInt8('\t') || b == UInt8('\n') || b == UInt8('\r')
            p.pos += 1
        else
            break
        end
    end
    return nothing
end

@inline function _jp_hex_val(b::UInt8)::Int
    (b >= UInt8('0') && b <= UInt8('9')) && return Int(b - UInt8('0'))
    (b >= UInt8('a') && b <= UInt8('f')) && return Int(b - UInt8('a')) + 10
    (b >= UInt8('A') && b <= UInt8('F')) && return Int(b - UInt8('A')) + 10
    return -1
end

function _jp_read_hex4(p::_JsonParser)::Tuple{Bool, UInt32}
    p.pos + 3 <= p.len || return false, UInt32(0)
    val = UInt32(0)
    @inbounds for k in 0:3
        hv = _jp_hex_val(codeunit(p.s, p.pos + k))
        hv < 0 && return false, UInt32(0)
        val = (val << 4) | UInt32(hv)
    end
    p.pos += 4
    return true, val
end

function _jp_parse_string!(p::_JsonParser)::Tuple{Bool, String}
    @inbounds if p.pos > p.len || codeunit(p.s, p.pos) != UInt8('"')
        p.err = "Expected '\"'"
        return false, ""
    end
    p.pos += 1
    io = IOBuffer()
    @inbounds while p.pos <= p.len
        b = codeunit(p.s, p.pos)
        if b == UInt8('"')
            p.pos += 1
            return true, String(take!(io))
        elseif b < 0x20
            p.err = "Unescaped control character in JSON string"
            return false, ""
        elseif b == UInt8('\\')
            p.pos += 1
            if p.pos > p.len
                p.err = "Unterminated escape in JSON string"
                return false, ""
            end
            esc = codeunit(p.s, p.pos)
            p.pos += 1
            if esc == UInt8('"')
                write(io, UInt8('"'))
            elseif esc == UInt8('\\')
                write(io, UInt8('\\'))
            elseif esc == UInt8('/')
                write(io, UInt8('/'))
            elseif esc == UInt8('b')
                write(io, UInt8('\b'))
            elseif esc == UInt8('f')
                write(io, UInt8('\f'))
            elseif esc == UInt8('n')
                write(io, UInt8('\n'))
            elseif esc == UInt8('r')
                write(io, UInt8('\r'))
            elseif esc == UInt8('t')
                write(io, UInt8('\t'))
            elseif esc == UInt8('u')
                ok1, u1 = _jp_read_hex4(p)
                if !ok1
                    p.err = "Invalid \\uXXXX escape in JSON string"
                    return false, ""
                end
                if u1 >= UInt32(0xD800) && u1 <= UInt32(0xDBFF)
                    if p.pos + 5 <= p.len &&
                            codeunit(p.s, p.pos) == UInt8('\\') &&
                            codeunit(p.s, p.pos + 1) == UInt8('u')
                        saved = p.pos
                        p.pos += 2
                        ok2, u2 = _jp_read_hex4(p)
                        if ok2 && u2 >= UInt32(0xDC00) && u2 <= UInt32(0xDFFF)
                            cp = UInt32(0x00010000) +
                                ((u1 - UInt32(0xD800)) << 10) +
                                (u2 - UInt32(0xDC00))
                            print(io, Char(cp))
                        else
                            p.pos = saved
                            print(io, Char(0xFFFD))
                        end
                    else
                        print(io, Char(0xFFFD))
                    end
                elseif u1 >= UInt32(0xDC00) && u1 <= UInt32(0xDFFF)
                    print(io, Char(0xFFFD))
                else
                    print(io, Char(u1))
                end
            else
                p.err = "Invalid escape sequence in JSON string"
                return false, ""
            end
        else
            write(io, b)
            p.pos += 1
        end
    end
    p.err = "Unterminated JSON string"
    return false, ""
end

@inline _jp_is_digit(b::UInt8)::Bool = b >= UInt8('0') && b <= UInt8('9')

function _jp_parse_number!(p::_JsonParser)::Tuple{Bool, JsonVal}
    start = p.pos
    is_float = false
    @inbounds begin
        if p.pos <= p.len && codeunit(p.s, p.pos) == UInt8('-')
            p.pos += 1
        end
        if p.pos > p.len
            p.err = "Invalid JSON number"
            return false, j_null()
        end
        b0 = codeunit(p.s, p.pos)
        if b0 == UInt8('0')
            p.pos += 1
            if p.pos <= p.len && _jp_is_digit(codeunit(p.s, p.pos))
                p.err = "Leading zeros not permitted in JSON number"
                return false, j_null()
            end
        elseif b0 >= UInt8('1') && b0 <= UInt8('9')
            p.pos += 1
            while p.pos <= p.len && _jp_is_digit(codeunit(p.s, p.pos))
                p.pos += 1
            end
        else
            p.err = "Invalid JSON number"
            return false, j_null()
        end
        if p.pos <= p.len && codeunit(p.s, p.pos) == UInt8('.')
            is_float = true
            p.pos += 1
            if p.pos > p.len || !_jp_is_digit(codeunit(p.s, p.pos))
                p.err = "Expected digit after decimal point"
                return false, j_null()
            end
            while p.pos <= p.len && _jp_is_digit(codeunit(p.s, p.pos))
                p.pos += 1
            end
        end
        if p.pos <= p.len &&
                (codeunit(p.s, p.pos) == UInt8('e') || codeunit(p.s, p.pos) == UInt8('E'))
            is_float = true
            p.pos += 1
            if p.pos <= p.len &&
                    (codeunit(p.s, p.pos) == UInt8('+') || codeunit(p.s, p.pos) == UInt8('-'))
                p.pos += 1
            end
            if p.pos > p.len || !_jp_is_digit(codeunit(p.s, p.pos))
                p.err = "Expected exponent digits"
                return false, j_null()
            end
            while p.pos <= p.len && _jp_is_digit(codeunit(p.s, p.pos))
                p.pos += 1
            end
        end
    end
    num_str = SubString(p.s, start, prevind(p.s, p.pos))
    if !is_float
        iv = tryparse(Int64, num_str)
        iv !== nothing && return true, j_int(iv)
    end
    fv = tryparse(Float64, num_str)
    if fv === nothing || !isfinite(fv)
        p.err = "JSON number out of range"
        return false, j_null()
    end
    return true, j_num(fv)
end

function _jp_match_lit!(p::_JsonParser, lit::String)::Bool
    n = ncodeunits(lit)
    p.pos + n - 1 <= p.len || return false
    @inbounds for k in 1:n
        codeunit(p.s, p.pos + k - 1) == codeunit(lit, k) || return false
    end
    p.pos += n
    return true
end

function _jp_parse_value!(p::_JsonParser)::Tuple{Bool, JsonVal}
    _jp_skip_ws!(p)
    if p.pos > p.len
        p.err = "Unexpected end of JSON input"
        return false, j_null()
    end
    b = @inbounds codeunit(p.s, p.pos)
    if b == UInt8('{')
        p.depth += 1
        if p.depth > 64
            p.err = "JSON nesting depth exceeded"
            return false, j_null()
        end
        p.pos += 1
        _jp_skip_ws!(p)
        obj = j_obj()
        @inbounds if p.pos <= p.len && codeunit(p.s, p.pos) == UInt8('}')
            p.pos += 1
            p.depth -= 1
            return true, obj
        end
        while true
            _jp_skip_ws!(p)
            okk, key = _jp_parse_string!(p)
            okk || return false, j_null()
            _jp_skip_ws!(p)
            @inbounds if p.pos > p.len || codeunit(p.s, p.pos) != UInt8(':')
                p.err = "Expected ':' after object key"
                return false, j_null()
            end
            p.pos += 1
            okv, val = _jp_parse_value!(p)
            okv || return false, j_null()
            j_set!(obj, key, val)
            _jp_skip_ws!(p)
            if p.pos > p.len
                p.err = "Unterminated JSON object"
                return false, j_null()
            end
            sep = @inbounds codeunit(p.s, p.pos)
            if sep == UInt8('}')
                p.pos += 1
                p.depth -= 1
                return true, obj
            elseif sep == UInt8(',')
                p.pos += 1
            else
                p.err = "Expected ',' or '}' in JSON object"
                return false, j_null()
            end
        end
    elseif b == UInt8('[')
        p.depth += 1
        if p.depth > 64
            p.err = "JSON nesting depth exceeded"
            return false, j_null()
        end
        p.pos += 1
        _jp_skip_ws!(p)
        arr = JsonVal[]
        @inbounds if p.pos <= p.len && codeunit(p.s, p.pos) == UInt8(']')
            p.pos += 1
            p.depth -= 1
            return true, j_arr(arr)
        end
        while true
            okv, val = _jp_parse_value!(p)
            okv || return false, j_null()
            push!(arr, val)
            _jp_skip_ws!(p)
            if p.pos > p.len
                p.err = "Unterminated JSON array"
                return false, j_null()
            end
            sep = @inbounds codeunit(p.s, p.pos)
            if sep == UInt8(']')
                p.pos += 1
                p.depth -= 1
                return true, j_arr(arr)
            elseif sep == UInt8(',')
                p.pos += 1
            else
                p.err = "Expected ',' or ']' in JSON array"
                return false, j_null()
            end
        end
    elseif b == UInt8('"')
        oks, sv = _jp_parse_string!(p)
        return oks, oks ? j_str(sv) : j_null()
    elseif b == UInt8('t')
        if _jp_match_lit!(p, "true")
            return true, j_bool(true)
        end
        p.err = "Invalid token"
        return false, j_null()
    elseif b == UInt8('f')
        if _jp_match_lit!(p, "false")
            return true, j_bool(false)
        end
        p.err = "Invalid token"
        return false, j_null()
    elseif b == UInt8('n')
        if _jp_match_lit!(p, "null")
            return true, j_null()
        end
        p.err = "Invalid token"
        return false, j_null()
    elseif b == UInt8('-') || _jp_is_digit(b)
        return _jp_parse_number!(p)
    else
        p.err = "Unexpected character in JSON"
        return false, j_null()
    end
end

function json_parse(s::String)::Tuple{Bool, String, JsonVal}
    p = _JsonParser(s, 1, ncodeunits(s), 0, "")
    ok, val = _jp_parse_value!(p)
    ok || return false, p.err, j_null()
    _jp_skip_ws!(p)
    if p.pos <= p.len
        return false, "Trailing characters after JSON value", j_null()
    end
    return true, "", val
end

const _B64_ALPHABET = codeunits(
    "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",
)

function base64_encode(bytes::Vector{UInt8})::String
    n = length(bytes)
    n == 0 && return ""
    out_len = cld(n, 3) * 4
    out = Vector{UInt8}(undef, out_len)
    i = 1
    j = 1
    @inbounds while i <= n
        b0 = UInt32(bytes[i])
        has1 = i + 1 <= n
        has2 = i + 2 <= n
        b1 = has1 ? UInt32(bytes[i + 1]) : UInt32(0)
        b2 = has2 ? UInt32(bytes[i + 2]) : UInt32(0)
        triple = (b0 << 16) | (b1 << 8) | b2
        out[j] = _B64_ALPHABET[((triple >> 18) & 0x3f) + 1]
        out[j + 1] = _B64_ALPHABET[((triple >> 12) & 0x3f) + 1]
        out[j + 2] = has1 ? _B64_ALPHABET[((triple >> 6) & 0x3f) + 1] : UInt8('=')
        out[j + 3] = has2 ? _B64_ALPHABET[(triple & 0x3f) + 1] : UInt8('=')
        i += 3
        j += 4
    end
    return String(out)
end
