const TOK_EOF = UInt8(0)
const TOK_NUM = UInt8(1)
const TOK_IDENT = UInt8(2)
const TOK_PLUS = UInt8(3)
const TOK_MINUS = UInt8(4)
const TOK_STAR = UInt8(5)
const TOK_SLASH = UInt8(6)
const TOK_CARET = UInt8(7)
const TOK_LPAREN = UInt8(8)
const TOK_RPAREN = UInt8(9)
const TOK_COMMA = UInt8(10)
const TOK_EQ = UInt8(11)
const TOK_SEP = UInt8(12)

const OP_CONST = UInt8(1)
const OP_LOAD = UInt8(2)
const OP_STORE = UInt8(3)
const OP_NEG = UInt8(4)
const OP_ADD = UInt8(5)
const OP_SUB = UInt8(6)
const OP_MUL = UInt8(7)
const OP_DIV = UInt8(8)
const OP_POW = UInt8(9)
const OP_SIN = UInt8(10)
const OP_COS = UInt8(11)
const OP_TAN = UInt8(12)
const OP_ASIN = UInt8(13)
const OP_ACOS = UInt8(14)
const OP_ATAN = UInt8(15)
const OP_ATAN2 = UInt8(16)
const OP_SINH = UInt8(17)
const OP_COSH = UInt8(18)
const OP_TANH = UInt8(19)
const OP_EXP = UInt8(20)
const OP_LOG = UInt8(21)
const OP_LOG10 = UInt8(22)
const OP_SQRT = UInt8(23)
const OP_ABS = UInt8(24)
const OP_SIGN = UInt8(25)
const OP_HYPOT = UInt8(26)
const OP_MIN = UInt8(27)
const OP_MAX = UInt8(28)
const OP_CLAMP = UInt8(29)
const OP_STEP = UInt8(30)

const SLOT_X = Int32(1)
const SLOT_Y = Int32(2)
const SLOT_Z = Int32(3)
const SLOT_T = Int32(4)
const SLOT_R = Int32(5)
const SLOT_RHO = Int32(6)
const SLOT_FIRST_USER = Int32(12)

struct ExprToken
    kind::UInt8
    num::Float64
    text::String
    line::Int32
end

struct ExprOp
    code::UInt8
    arg::Int32
end

mutable struct ExprProgram
    ops::Vector{ExprOp}
    consts::Vector{Float64}
    vars::Vector{Float64}
    stack::Vector{Float64}
    bx_slot::Int32
    by_slot::Int32
    bz_slot::Int32
    ex_slot::Int32
    ey_slot::Int32
    ez_slot::Int32
    has_e::Bool
    is_time_dep::Bool
    domain_err::Bool
end

function ExprProgram()
    vars = zeros(Float64, 11)
    vars[7] = Float64(pi)
    vars[8] = exp(1.0)
    vars[9] = R_EARTH
    vars[10] = R_EARTH
    vars[11] = C_SI
    return ExprProgram(
        ExprOp[],
        Float64[],
        vars,
        zeros(Float64, 32),
        Int32(0), Int32(0), Int32(0),
        Int32(0), Int32(0), Int32(0),
        false,
        false,
        false,
    )
end

@inline _is_ascii_digit(b::UInt8)::Bool = b >= UInt8('0') && b <= UInt8('9')

@inline function _is_ident_start(b::UInt8)::Bool
    return (b >= UInt8('a') && b <= UInt8('z')) ||
        (b >= UInt8('A') && b <= UInt8('Z')) ||
        b == UInt8('_')
end

@inline _is_ident_char(b::UInt8)::Bool = _is_ident_start(b) || _is_ascii_digit(b)

function _tokenize_expr(code::String)::Tuple{Bool, String, Vector{ExprToken}}
    toks = ExprToken[]
    bytes = codeunits(code)
    n = length(bytes)
    i = 1
    line = Int32(1)

    while i <= n
        b = bytes[i]
        if b == UInt8(' ') || b == UInt8('\t') || b == UInt8('\r')
            i += 1
        elseif b == UInt8('\n')
            push!(toks, ExprToken(TOK_SEP, 0.0, ";", line))
            line += Int32(1)
            i += 1
        elseif b == UInt8(';')
            push!(toks, ExprToken(TOK_SEP, 0.0, ";", line))
            i += 1
        elseif b == UInt8('#')
            while i <= n && bytes[i] != UInt8('\n')
                i += 1
            end
        elseif _is_ascii_digit(b) ||
                (b == UInt8('.') && i < n && _is_ascii_digit(bytes[i + 1]))
            start_i = i
            has_dot = (b == UInt8('.'))
            i += 1
            while i <= n
                bi = bytes[i]
                if _is_ascii_digit(bi)
                    i += 1
                elseif bi == UInt8('.') && !has_dot
                    has_dot = true
                    i += 1
                elseif bi == UInt8('_')
                    i += 1
                else
                    break
                end
            end
            if i <= n && (bytes[i] == UInt8('e') || bytes[i] == UInt8('E'))
                exp_i = i + 1
                if exp_i <= n && (bytes[exp_i] == UInt8('+') || bytes[exp_i] == UInt8('-'))
                    exp_i += 1
                end
                if exp_i <= n && _is_ascii_digit(bytes[exp_i])
                    i = exp_i
                    while i <= n && _is_ascii_digit(bytes[i])
                        i += 1
                    end
                end
            end
            raw = replace(SubString(code, start_i, i - 1), "_" => "")
            val = tryparse(Float64, raw)
            if val === nothing || !isfinite(val)
                return false, "Line $(line): invalid number '$(raw)'.", toks
            end
            push!(toks, ExprToken(TOK_NUM, val, "", line))
        elseif _is_ident_start(b)
            start_i = i
            i += 1
            while i <= n && _is_ident_char(bytes[i])
                i += 1
            end
            push!(
                toks,
                ExprToken(TOK_IDENT, 0.0, String(SubString(code, start_i, i - 1)), line),
            )
        elseif b == UInt8('+')
            push!(toks, ExprToken(TOK_PLUS, 0.0, "+", line)); i += 1
        elseif b == UInt8('-')
            push!(toks, ExprToken(TOK_MINUS, 0.0, "-", line)); i += 1
        elseif b == UInt8('*')
            push!(toks, ExprToken(TOK_STAR, 0.0, "*", line)); i += 1
        elseif b == UInt8('/')
            push!(toks, ExprToken(TOK_SLASH, 0.0, "/", line)); i += 1
        elseif b == UInt8('^')
            push!(toks, ExprToken(TOK_CARET, 0.0, "^", line)); i += 1
        elseif b == UInt8('(')
            push!(toks, ExprToken(TOK_LPAREN, 0.0, "(", line)); i += 1
        elseif b == UInt8(')')
            push!(toks, ExprToken(TOK_RPAREN, 0.0, ")", line)); i += 1
        elseif b == UInt8(',')
            push!(toks, ExprToken(TOK_COMMA, 0.0, ",", line)); i += 1
        elseif b == UInt8('=')
            push!(toks, ExprToken(TOK_EQ, 0.0, "=", line)); i += 1
        else
            return false, "Line $(line): unexpected character '$(Char(b))'.", toks
        end
    end
    push!(toks, ExprToken(TOK_EOF, 0.0, "", line))
    return true, "", toks
end

mutable struct _ExprParser
    toks::Vector{ExprToken}
    pos::Int
    prog::ExprProgram
    var_names::Vector{String}
    err::String
    cur_depth::Int
    max_depth::Int
end

function _builtin_var_slot(name::String)::Int32
    name == "x" && return Int32(1)
    name == "y" && return Int32(2)
    name == "z" && return Int32(3)
    name == "t" && return Int32(4)
    name == "r" && return Int32(5)
    name == "rho" && return Int32(6)
    name == "pi" && return Int32(7)
    name == "e" && return Int32(8)
    name == "Re" && return Int32(9)
    name == "R_e" && return Int32(10)
    name == "c" && return Int32(11)
    return Int32(0)
end

function _find_var_slot(p::_ExprParser, name::String)::Int32
    bi = _builtin_var_slot(name)
    if bi != Int32(0)
        bi == SLOT_T && (p.prog.is_time_dep = true)
        return bi
    end
    for i in eachindex(p.var_names)
        p.var_names[i] == name && return Int32(SLOT_FIRST_USER + Int32(i) - Int32(1))
    end
    return Int32(0)
end

function _ensure_user_slot!(p::_ExprParser, name::String)::Int32
    for i in eachindex(p.var_names)
        p.var_names[i] == name && return Int32(SLOT_FIRST_USER + Int32(i) - Int32(1))
    end
    push!(p.var_names, name)
    push!(p.prog.vars, 0.0)
    return Int32(SLOT_FIRST_USER + Int32(length(p.var_names)) - Int32(1))
end

@inline _cur_tok(p::_ExprParser)::ExprToken = p.toks[p.pos]
@inline _peek_tok(p::_ExprParser)::ExprToken = p.toks[min(p.pos + 1, length(p.toks))]

function _emit_op!(p::_ExprParser, code::UInt8, arg::Int32, delta::Int)::Nothing
    push!(p.prog.ops, ExprOp(code, arg))
    p.cur_depth += delta
    p.cur_depth > p.max_depth && (p.max_depth = p.cur_depth)
    return nothing
end

function _parse_expr!(p::_ExprParser)::Bool
    !isempty(p.err) && return false
    _parse_term!(p) || return false
    while isempty(p.err)
        tk = _cur_tok(p).kind
        if tk == TOK_PLUS
            p.pos += 1
            _parse_term!(p) || return false
            _emit_op!(p, OP_ADD, Int32(0), -1)
        elseif tk == TOK_MINUS
            p.pos += 1
            _parse_term!(p) || return false
            _emit_op!(p, OP_SUB, Int32(0), -1)
        else
            break
        end
    end
    return isempty(p.err)
end

function _parse_term!(p::_ExprParser)::Bool
    !isempty(p.err) && return false
    _parse_unary!(p) || return false
    while isempty(p.err)
        tk = _cur_tok(p).kind
        if tk == TOK_STAR
            p.pos += 1
            _parse_unary!(p) || return false
            _emit_op!(p, OP_MUL, Int32(0), -1)
        elseif tk == TOK_SLASH
            p.pos += 1
            _parse_unary!(p) || return false
            _emit_op!(p, OP_DIV, Int32(0), -1)
        else
            break
        end
    end
    return isempty(p.err)
end

function _parse_power!(p::_ExprParser)::Bool
    !isempty(p.err) && return false
    _parse_primary!(p) || return false
    if isempty(p.err) && _cur_tok(p).kind == TOK_CARET
        p.pos += 1
        _parse_unary!(p) || return false
        _emit_op!(p, OP_POW, Int32(0), -1)
    end
    return isempty(p.err)
end

function _parse_unary!(p::_ExprParser)::Bool
    !isempty(p.err) && return false
    tk = _cur_tok(p).kind
    if tk == TOK_PLUS
        p.pos += 1
        return _parse_unary!(p)
    elseif tk == TOK_MINUS
        p.pos += 1
        _parse_unary!(p) || return false
        _emit_op!(p, OP_NEG, Int32(0), 0)
        return true
    end
    return _parse_power!(p)
end

function _emit_func_call!(p::_ExprParser, fname::String, nargs::Int, line::Int32)::Bool
    if fname == "sin" && nargs == 1
        _emit_op!(p, OP_SIN, Int32(0), 0); return true
    elseif fname == "cos" && nargs == 1
        _emit_op!(p, OP_COS, Int32(0), 0); return true
    elseif fname == "tan" && nargs == 1
        _emit_op!(p, OP_TAN, Int32(0), 0); return true
    elseif fname == "asin" && nargs == 1
        _emit_op!(p, OP_ASIN, Int32(0), 0); return true
    elseif fname == "acos" && nargs == 1
        _emit_op!(p, OP_ACOS, Int32(0), 0); return true
    elseif fname == "atan" && nargs == 1
        _emit_op!(p, OP_ATAN, Int32(0), 0); return true
    elseif (fname == "atan" || fname == "atan2") && nargs == 2
        _emit_op!(p, OP_ATAN2, Int32(0), -1); return true
    elseif fname == "sinh" && nargs == 1
        _emit_op!(p, OP_SINH, Int32(0), 0); return true
    elseif fname == "cosh" && nargs == 1
        _emit_op!(p, OP_COSH, Int32(0), 0); return true
    elseif fname == "tanh" && nargs == 1
        _emit_op!(p, OP_TANH, Int32(0), 0); return true
    elseif fname == "exp" && nargs == 1
        _emit_op!(p, OP_EXP, Int32(0), 0); return true
    elseif fname == "log" && nargs == 1
        _emit_op!(p, OP_LOG, Int32(0), 0); return true
    elseif fname == "log10" && nargs == 1
        _emit_op!(p, OP_LOG10, Int32(0), 0); return true
    elseif fname == "sqrt" && nargs == 1
        _emit_op!(p, OP_SQRT, Int32(0), 0); return true
    elseif fname == "abs" && nargs == 1
        _emit_op!(p, OP_ABS, Int32(0), 0); return true
    elseif fname == "sign" && nargs == 1
        _emit_op!(p, OP_SIGN, Int32(0), 0); return true
    elseif fname == "step" && nargs == 1
        _emit_op!(p, OP_STEP, Int32(0), 0); return true
    elseif fname == "hypot" && nargs == 2
        _emit_op!(p, OP_HYPOT, Int32(0), -1); return true
    elseif fname == "min" && nargs == 2
        _emit_op!(p, OP_MIN, Int32(0), -1); return true
    elseif fname == "max" && nargs == 2
        _emit_op!(p, OP_MAX, Int32(0), -1); return true
    elseif fname == "clamp" && nargs == 3
        _emit_op!(p, OP_CLAMP, Int32(0), -2); return true
    end
    p.err = "Line $(line): unsupported function '$(fname)' with $(nargs) argument(s)."
    return false
end

function _parse_primary!(p::_ExprParser)::Bool
    tok = _cur_tok(p)
    if tok.kind == TOK_NUM
        p.pos += 1
        push!(p.prog.consts, tok.num)
        _emit_op!(p, OP_CONST, Int32(length(p.prog.consts)), 1)
        return true
    elseif tok.kind == TOK_LPAREN
        p.pos += 1
        _parse_expr!(p) || return false
        if _cur_tok(p).kind != TOK_RPAREN
            p.err = "Line $(tok.line): expected ')'."
            return false
        end
        p.pos += 1
        return true
    elseif tok.kind == TOK_IDENT
        p.pos += 1
        if _cur_tok(p).kind == TOK_LPAREN
            p.pos += 1
            nargs = 0
            if _cur_tok(p).kind != TOK_RPAREN
                while true
                    _parse_expr!(p) || return false
                    nargs += 1
                    if _cur_tok(p).kind == TOK_COMMA
                        p.pos += 1
                    else
                        break
                    end
                end
            end
            if _cur_tok(p).kind != TOK_RPAREN
                p.err = "Line $(tok.line): expected ')' after arguments to '$(tok.text)'."
                return false
            end
            p.pos += 1
            return _emit_func_call!(p, tok.text, nargs, tok.line)
        end
        slot = _find_var_slot(p, tok.text)
        if slot == Int32(0)
            p.err = "Line $(tok.line): undefined variable '$(tok.text)'."
            return false
        end
        _emit_op!(p, OP_LOAD, slot, 1)
        return true
    end
    p.err = "Line $(tok.line): expected number, variable, or '('."
    return false
end

function _run_vm!(prog::ExprProgram, r::Vec3, t::Float64)::Nothing
    vars = prog.vars
    vars[1] = r.x
    vars[2] = r.y
    vars[3] = r.z
    vars[4] = t
    r2 = norm2(r)
    vars[5] = sqrt(r2)
    vars[6] = hypot(r.x, r.y)
    prog.domain_err = false

    stk = prog.stack
    consts = prog.consts
    ops = prog.ops
    sp = 0

    @inbounds for op in ops
        c = op.code
        if c == OP_CONST
            sp += 1
            stk[sp] = consts[op.arg]
        elseif c == OP_LOAD
            sp += 1
            stk[sp] = vars[op.arg]
        elseif c == OP_STORE
            vars[op.arg] = stk[sp]
            sp -= 1
        elseif c == OP_NEG
            stk[sp] = -stk[sp]
        elseif c == OP_ADD
            sp -= 1
            stk[sp] = stk[sp] + stk[sp + 1]
        elseif c == OP_SUB
            sp -= 1
            stk[sp] = stk[sp] - stk[sp + 1]
        elseif c == OP_MUL
            sp -= 1
            stk[sp] = stk[sp] * stk[sp + 1]
        elseif c == OP_DIV
            sp -= 1
            stk[sp] = stk[sp] / stk[sp + 1]
        elseif c == OP_POW
            sp -= 1
            a = stk[sp]
            b = stk[sp + 1]
            if (a < 0.0 && b != floor(b)) || (a == 0.0 && b < 0.0) ||
                    !isfinite(a) || !isfinite(b)
                prog.domain_err = true
                stk[sp] = NaN
            else
                stk[sp] = a^b
            end
        elseif c == OP_SIN
            a = stk[sp]
            isfinite(a) || (prog.domain_err = true; return nothing)
            stk[sp] = sin(a)
        elseif c == OP_COS
            a = stk[sp]
            isfinite(a) || (prog.domain_err = true; return nothing)
            stk[sp] = cos(a)
        elseif c == OP_TAN
            a = stk[sp]
            isfinite(a) || (prog.domain_err = true; return nothing)
            stk[sp] = tan(a)
        elseif c == OP_ASIN
            a = stk[sp]
            if !isfinite(a) || abs(a) > 1.0
                prog.domain_err = true
                return nothing
            end
            stk[sp] = asin(a)
        elseif c == OP_ACOS
            a = stk[sp]
            if !isfinite(a) || abs(a) > 1.0
                prog.domain_err = true
                return nothing
            end
            stk[sp] = acos(a)
        elseif c == OP_ATAN
            a = stk[sp]
            isfinite(a) || (prog.domain_err = true; return nothing)
            stk[sp] = atan(a)
        elseif c == OP_ATAN2
            sp -= 1
            a = stk[sp]; b = stk[sp + 1]
            (isfinite(a) && isfinite(b)) || (prog.domain_err = true; return nothing)
            stk[sp] = atan(a, b)
        elseif c == OP_SINH
            a = stk[sp]
            isfinite(a) || (prog.domain_err = true; return nothing)
            stk[sp] = sinh(a)
        elseif c == OP_COSH
            a = stk[sp]
            isfinite(a) || (prog.domain_err = true; return nothing)
            stk[sp] = cosh(a)
        elseif c == OP_TANH
            a = stk[sp]
            isfinite(a) || (prog.domain_err = true; return nothing)
            stk[sp] = tanh(a)
        elseif c == OP_EXP
            a = stk[sp]
            isfinite(a) || (prog.domain_err = true; return nothing)
            stk[sp] = exp(a)
        elseif c == OP_LOG
            a = stk[sp]
            if !isfinite(a) || a <= 0.0
                prog.domain_err = true
                return nothing
            end
            stk[sp] = log(a)
        elseif c == OP_LOG10
            a = stk[sp]
            if !isfinite(a) || a <= 0.0
                prog.domain_err = true
                return nothing
            end
            stk[sp] = log10(a)
        elseif c == OP_SQRT
            a = stk[sp]
            if !isfinite(a) || a < 0.0
                prog.domain_err = true
                return nothing
            end
            stk[sp] = sqrt(a)
        elseif c == OP_ABS
            a = stk[sp]
            isfinite(a) || (prog.domain_err = true; return nothing)
            stk[sp] = abs(a)
        elseif c == OP_SIGN
            a = stk[sp]
            isfinite(a) || (prog.domain_err = true; return nothing)
            stk[sp] = sign(a)
        elseif c == OP_STEP
            a = stk[sp]
            isfinite(a) || (prog.domain_err = true; return nothing)
            stk[sp] = a >= 0.0 ? 1.0 : 0.0
        elseif c == OP_HYPOT
            sp -= 1
            a = stk[sp]; b = stk[sp + 1]
            (isfinite(a) && isfinite(b)) || (prog.domain_err = true; return nothing)
            stk[sp] = hypot(a, b)
        elseif c == OP_MIN
            sp -= 1
            a = stk[sp]; b = stk[sp + 1]
            (isfinite(a) && isfinite(b)) || (prog.domain_err = true; return nothing)
            stk[sp] = min(a, b)
        elseif c == OP_MAX
            sp -= 1
            a = stk[sp]; b = stk[sp + 1]
            (isfinite(a) && isfinite(b)) || (prog.domain_err = true; return nothing)
            stk[sp] = max(a, b)
        elseif c == OP_CLAMP
            sp -= 2
            a = stk[sp]; lo = stk[sp + 1]; hi = stk[sp + 2]
            if !(isfinite(a) && isfinite(lo) && isfinite(hi) && lo <= hi)
                prog.domain_err = true
                return nothing
            end
            stk[sp] = clamp(a, lo, hi)
        end
        if sp > 0 && !isfinite(stk[sp])
            prog.domain_err = true
            return nothing
        end
    end
    return nothing
end

@inline function eval_expr_eb!(prog::ExprProgram, r::Vec3, t::Float64)::Tuple{Vec3, Vec3}
    _run_vm!(prog, r, t)
    if prog.domain_err
        return Vec3(NaN, NaN, NaN), Vec3(NaN, NaN, NaN)
    end
    vars = prog.vars
    bx = prog.bx_slot > Int32(0) ? @inbounds(vars[prog.bx_slot]) : 0.0
    by = prog.by_slot > Int32(0) ? @inbounds(vars[prog.by_slot]) : 0.0
    bz = prog.bz_slot > Int32(0) ? @inbounds(vars[prog.bz_slot]) : 0.0
    ex = prog.ex_slot > Int32(0) ? @inbounds(vars[prog.ex_slot]) : 0.0
    ey = prog.ey_slot > Int32(0) ? @inbounds(vars[prog.ey_slot]) : 0.0
    ez = prog.ez_slot > Int32(0) ? @inbounds(vars[prog.ez_slot]) : 0.0
    return Vec3(ex, ey, ez), Vec3(bx, by, bz)
end

function compile_expr_program(code::String)::Tuple{Bool, String, ExprProgram}
    prog = ExprProgram()
    isempty(strip(code)) && return false, "Expression buffer is empty.", prog
    ok_tok, err_tok, toks = _tokenize_expr(code)
    ok_tok || return false, err_tok, prog

    p = _ExprParser(toks, 1, prog, String[], "", 0, 1)
    while _cur_tok(p).kind != TOK_EOF && isempty(p.err)
        while _cur_tok(p).kind == TOK_SEP
            p.pos += 1
        end
        _cur_tok(p).kind == TOK_EOF && break
        tok = _cur_tok(p)
        if tok.kind != TOK_IDENT || _peek_tok(p).kind != TOK_EQ
            p.err = "Line $(tok.line): expected assignment `name = expr`."
            break
        end
        _builtin_var_slot(tok.text) != Int32(0) && (
            p.err = "Line $(tok.line): cannot assign to reserved name '$(tok.text)'.";
            break
        )
        p.pos += 2
        _parse_expr!(p) || break
        if _cur_tok(p).kind != TOK_SEP && _cur_tok(p).kind != TOK_EOF
            p.err = "Line $(_cur_tok(p).line): unexpected trailing token."
            break
        end
        slot = _ensure_user_slot!(p, tok.text)
        _emit_op!(p, OP_STORE, slot, -1)
        tok.text == "Bx" && (prog.bx_slot = slot)
        tok.text == "By" && (prog.by_slot = slot)
        tok.text == "Bz" && (prog.bz_slot = slot)
        tok.text == "Ex" && (prog.ex_slot = slot; prog.has_e = true)
        tok.text == "Ey" && (prog.ey_slot = slot; prog.has_e = true)
        tok.text == "Ez" && (prog.ez_slot = slot; prog.has_e = true)
    end
    isempty(p.err) || return false, p.err, prog

    if prog.bx_slot == Int32(0) && prog.by_slot == Int32(0) && prog.bz_slot == Int32(0)
        return false, "Assign at least one of Bx, By, Bz (in SI units).", prog
    end
    length(prog.stack) < max(p.max_depth + 4, 32) &&
        resize!(prog.stack, max(p.max_depth + 4, 32))
    return true, "", prog
end
