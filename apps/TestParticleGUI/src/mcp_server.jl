# Non-blocking localhost MCP Streamable HTTP server (Strata.IOPollEndpoint)
# and auto-discovering --mcp-stdio bridge.

const MCP_PROTOCOL_LATEST = "2025-03-26"
const MCP_PROTOCOL_PREV = "2024-11-05"
const MCP_SERVER_NAME = "testparticle-gui"
const MCP_SERVER_VERSION = "0.3.0"
const MCP_IDLE_TIMEOUT_NS = UInt64(60_000_000_000)

const MCP_FWD_OK = Int32(0)
const MCP_FWD_UNREACHABLE = Int32(1)
const MCP_FWD_SEND_FAILED = Int32(2)
const MCP_FWD_RECV_FAILED = Int32(3)

function _reset_mcp_conn!(c::McpConn)::Nothing
    io_close!(c.ep)
    c.rx_len = 0
    c.tx_offset = 0
    c.tx_len = 0
    c.close_after_tx = false
    c.last_active_ns = UInt64(0)
    return nothing
end

function mcp_endpoint_url(srv::McpServer)::String
    p = srv.port == UInt16(0) ? MCP_DEFAULT_PORT : srv.port
    return "http://127.0.0.1:" * string(p) * "/mcp"
end

function mcp_gemini_cli_command(srv::McpServer)::String
    url = mcp_endpoint_url(srv)
    if srv.require_auth
        tok = isempty(srv.token) ? load_or_create_agent_token(srv.config_dir) : srv.token
        return "gemini mcp add --transport http testparticle-gui " * url *
            " -H \"Authorization: Bearer " * tok * "\""
    end
    return "gemini mcp add --transport http testparticle-gui " * url
end

function mcp_json_snippet(srv::McpServer)::String
    url = mcp_endpoint_url(srv)
    entry = j_obj("serverUrl" => j_str(url))
    if srv.require_auth
        tok = isempty(srv.token) ? load_or_create_agent_token(srv.config_dir) : srv.token
        j_set!(entry, "headers", j_obj("Authorization" => j_str("Bearer " * tok)))
    end
    root = j_obj("mcpServers" => j_obj("testparticle-gui" => entry))
    return json_string(root)
end

function mcp_server_start!(
        srv::McpServer;
        port::UInt16 = MCP_DEFAULT_PORT,
        config_dir::String = srv.config_dir,
    )::Bool
    mcp_server_stop!(srv)
    isempty(config_dir) || (srv.config_dir = config_dir)
    if isempty(srv.token)
        srv.token = load_or_create_agent_token(srv.config_dir)
    end
    if srv.require_auth && isempty(srv.token)
        srv.last_error = "Failed to generate secure bearer token"
        srv.active = false
        srv.port = UInt16(0)
        _update_mcp_status_strings!(srv)
        return false
    end

    sid = _generate_secret_hex()
    oid = _generate_secret_hex()
    if isempty(sid) || isempty(oid)
        srv.last_error = "Failed to generate secure session ID"
        srv.active = false
        srv.port = UInt16(0)
        _update_mcp_status_strings!(srv)
        return false
    end

    ok = io_listen_tcp!(srv.listener; host = "127.0.0.1", port = port, backlog = Int32(8))
    if !ok && port != UInt16(0)
        ok = io_listen_tcp!(
            srv.listener; host = "127.0.0.1", port = UInt16(0), backlog = Int32(8),
        )
    end
    if !ok
        srv.last_error = "Could not bind 127.0.0.1:" * string(port)
        srv.active = false
        srv.port = UInt16(0)
        _update_mcp_status_strings!(srv)
        return false
    end

    srv.port = io_local_port(srv.listener)
    srv.active = true
    srv.session_id = sid
    srv.owner_id = oid
    srv.last_error = ""
    _write_agent_discovery!(srv)
    _update_mcp_status_strings!(srv)
    return true
end

function mcp_server_stop!(srv::McpServer)::Nothing
    for c in srv.conns
        _reset_mcp_conn!(c)
    end
    io_close!(srv.listener)
    _remove_agent_discovery!(srv)
    srv.active = false
    srv.port = UInt16(0)
    srv.owner_id = ""
    _update_mcp_status_strings!(srv)
    return nothing
end

function mcp_regenerate_token!(srv::McpServer)::String
    tok = _generate_secret_hex()
    if isempty(tok)
        srv.last_error = "Failed to generate secure bearer token"
        _update_mcp_status_strings!(srv)
        return ""
    end
    srv.token = tok
    srv.last_error = ""
    save_agent_token!(srv.config_dir, tok)
    srv.active && _write_agent_discovery!(srv)
    _update_mcp_status_strings!(srv)
    return tok
end

function _find_crlfcrlf(buf::Vector{UInt8}, len::Int)::Int
    len < 4 && return 0
    @inbounds for i in 1:(len - 3)
        if buf[i] == 0x0d && buf[i + 1] == 0x0a &&
                buf[i + 2] == 0x0d && buf[i + 3] == 0x0a
            return i + 3
        end
    end
    return 0
end

function _ascii_ieq_prefix(s::AbstractString, prefix::String)::Bool
    np = ncodeunits(prefix)
    ncodeunits(s) < np && return false
    @inbounds for i in 1:np
        b1 = codeunit(s, i)
        b2 = codeunit(prefix, i)
        (b1 >= UInt8('A') && b1 <= UInt8('Z')) && (b1 += UInt8(32))
        (b2 >= UInt8('A') && b2 <= UInt8('Z')) && (b2 += UInt8(32))
        b1 == b2 || return false
    end
    return true
end

function _is_localhost_host(host::String)::Bool
    isempty(host) && return false
    h = lowercase(String(strip(host)))
    if startswith(h, "[::1]")
        rest = SubString(h, 6)
        return isempty(rest) || startswith(rest, ":")
    end
    cidx = findfirst(':', h)
    name = cidx === nothing ? h : String(SubString(h, 1, prevind(h, cidx)))
    return name == "127.0.0.1" || name == "localhost"
end

function _is_localhost_origin(origin::String)::Bool
    o = lowercase(String(strip(origin)))
    isempty(o) && return true
    for scheme in ("http://", "https://")
        startswith(o, scheme) || continue
        rest = SubString(o, ncodeunits(scheme) + 1)
        for host in ("127.0.0.1", "localhost", "[::1]")
            startswith(rest, host) || continue
            after_pos = ncodeunits(host) + 1
            after_pos > ncodeunits(rest) && return true
            next_b = codeunit(rest, after_pos)
            (next_b == UInt8(':') || next_b == UInt8('/')) && return true
        end
    end
    return false
end

function _queue_http_response!(
        c::McpConn,
        status_code::Int,
        status_text::String,
        content_type::String,
        body::String,
        session_id::String,
        close_conn::Bool;
        extra_header::String = "",
    )::Nothing
    body_bytes = ncodeunits(body)
    io = IOBuffer()
    write(io, "HTTP/1.1 ")
    print(io, status_code)
    write(io, " ")
    write(io, status_text)
    write(io, "\r\n")
    if !isempty(content_type)
        write(io, "Content-Type: ")
        write(io, content_type)
        write(io, "\r\n")
    end
    write(io, "Content-Length: ")
    print(io, body_bytes)
    write(io, "\r\n")
    if !isempty(session_id)
        write(io, "Mcp-Session-Id: ")
        write(io, session_id)
        write(io, "\r\n")
    end
    if !isempty(extra_header)
        write(io, extra_header)
        write(io, "\r\n")
    end
    write(io, close_conn ? "Connection: close\r\n\r\n" : "Connection: keep-alive\r\n\r\n")
    write(io, body)

    raw = take!(io)
    n = length(raw)
    if n > length(c.tx_buf)
        resize!(c.tx_buf, n)
    end
    @inbounds for i in 1:n
        c.tx_buf[i] = raw[i]
    end
    c.tx_offset = 0
    c.tx_len = n
    c.close_after_tx = close_conn
    return nothing
end

function _jsonrpc_ok(id_val::JsonVal, result_val::JsonVal)::String
    return json_string(
        j_obj("jsonrpc" => j_str("2.0"), "id" => id_val, "result" => result_val),
    )
end

function _jsonrpc_err(id_val::JsonVal, code::Int, msg::String)::String
    return json_string(
        j_obj(
            "jsonrpc" => j_str("2.0"),
            "id" => id_val,
            "error" => j_obj("code" => j_int(code), "message" => j_str(msg)),
        ),
    )
end

function _handle_mcp_jsonrpc!(
        srv::McpServer, app::AppState, body_str::String,
    )::Tuple{Int, String}
    ok, perr, req = json_parse(body_str)
    if !ok || req.kind != J_OBJ
        msg = ok ? "Invalid JSON-RPC request" : ("Parse error: " * perr)
        return 200, _jsonrpc_err(j_null(), -32700, msg)
    end

    method = j_str_field(req, "method", "")
    has_id = j_has(req, "id")
    id_val = has_id ? j_get(req, "id") : j_null()
    params = j_has(req, "params") ? j_get(req, "params") : j_obj()

    srv.request_count += Int64(1)
    srv.last_client_ns = time_ns()
    _update_mcp_status_strings!(srv)

    if !has_id || startswith(method, "notifications/")
        return 202, ""
    end

    if method == "initialize"
        c_ver = j_str_field(params, "protocolVersion", MCP_PROTOCOL_LATEST)
        use_ver = (c_ver == MCP_PROTOCOL_LATEST || c_ver == MCP_PROTOCOL_PREV) ?
            c_ver : MCP_PROTOCOL_LATEST
        res = j_obj(
            "protocolVersion" => j_str(use_ver),
            "capabilities" => j_obj("tools" => j_obj("listChanged" => j_bool(false))),
            "serverInfo" => j_obj(
                "name" => j_str(MCP_SERVER_NAME),
                "version" => j_str(MCP_SERVER_VERSION),
            ),
            "instructions" => j_str(
                "TestParticleGUI live charged-particle tracing simulator (SI units). " *
                    "Use get_state to inspect the current setup, set_preset/set_field/" *
                    "set_particles/set_solver/set_boundary to configure runs, " *
                    "analyze_trajectories and eval_field to inspect physics, and " *
                    "capture_screenshot or export_outputs to produce visuals and files.",
            ),
        )
        return 200, _jsonrpc_ok(id_val, res)
    elseif method == "ping"
        return 200, _jsonrpc_ok(id_val, j_obj())
    elseif method == "tools/list"
        return 200, _jsonrpc_ok(id_val, j_obj("tools" => agent_tool_schemas()))
    elseif method == "tools/call"
        params.kind == J_OBJ || return 200, _jsonrpc_err(id_val, -32602, "Invalid params")
        tname = j_str_field(params, "name", "")
        isempty(tname) && return 200, _jsonrpc_err(id_val, -32602, "Missing tool name")
        targs = j_has(params, "arguments") ? j_get(params, "arguments") : j_obj()
        is_err, content = try
            dispatch_agent_tool!(app, tname, targs)
        catch err
            detail = @_caught_error_msg(err)
            return 200, _jsonrpc_err(
                    id_val, -32603, "Internal error in tool '" * tname * "': " * detail,
                )
        end
        res = j_obj("content" => content, "isError" => j_bool(is_err))
        return 200, _jsonrpc_ok(id_val, res)
    end
    return 200, _jsonrpc_err(id_val, -32601, "Method not found: " * method)
end

function _append_conn_rx!(c::McpConn, n::Int)::Bool
    n <= 0 && return true
    new_len = c.rx_len + n
    if new_len > MCP_MAX_RX_BYTES
        return false
    end
    if new_len > length(c.rx_buf)
        new_cap = max(new_len, min(length(c.rx_buf) * 2, MCP_MAX_RX_BYTES))
        resize!(c.rx_buf, new_cap)
    end
    src = c.ep.rx_buf
    dst = c.rx_buf
    off = c.rx_len
    @inbounds for i in 1:n
        dst[off + i] = src[i]
    end
    c.rx_len = new_len
    return true
end

function _consume_conn_rx!(c::McpConn, n::Int)::Nothing
    n <= 0 && return nothing
    if n >= c.rx_len
        c.rx_len = 0
        return nothing
    end
    rem = c.rx_len - n
    buf = c.rx_buf
    @inbounds for i in 1:rem
        buf[i] = buf[n + i]
    end
    c.rx_len = rem
    return nothing
end

function _try_process_http!(srv::McpServer, app::AppState, c::McpConn)::Bool
    hdr_end = _find_crlfcrlf(c.rx_buf, c.rx_len)
    if hdr_end == 0
        if c.rx_len > 65536
            _queue_http_response!(
                c, 431, "Request Header Fields Too Large", "text/plain",
                "Headers too large", "", true,
            )
            return true
        end
        return false
    end

    hdr_str = String(c.rx_buf[1:(hdr_end - 4)])
    lines = split(hdr_str, "\r\n")
    isempty(lines) && begin
        _queue_http_response!(c, 400, "Bad Request", "text/plain", "Empty request", "", true)
        return true
    end
    req_parts = split(strip(lines[1]), ' ')
    if length(req_parts) < 3
        _queue_http_response!(
            c, 400, "Bad Request", "text/plain", "Malformed request line", "", true,
        )
        return true
    end
    method = uppercase(String(req_parts[1]))
    target = String(req_parts[2])
    version = uppercase(String(req_parts[3]))
    q_idx = findfirst('?', target)
    path = q_idx === nothing ? target : String(SubString(target, 1, prevind(target, q_idx)))

    host = ""
    origin = ""
    auth = ""
    conn_hdr = ""
    content_len = 0
    has_content_len = false
    has_chunked = false

    for i in 2:length(lines)
        ln = lines[i]
        c_idx = findfirst(':', ln)
        c_idx === nothing && continue
        k = lowercase(String(strip(SubString(ln, 1, prevind(ln, c_idx)))))
        v = String(strip(SubString(ln, nextind(ln, c_idx))))
        if k == "host"
            host = v
        elseif k == "origin"
            origin = v
        elseif k == "authorization"
            auth = v
        elseif k == "connection"
            conn_hdr = lowercase(v)
        elseif k == "content-length"
            parsed = tryparse(Int, v)
            if parsed === nothing || parsed < 0 ||
                    (has_content_len && parsed != content_len)
                _queue_http_response!(
                    c, 400, "Bad Request", "text/plain", "Invalid Content-Length", "", true,
                )
                return true
            end
            has_content_len = true
            content_len = parsed
        elseif k == "transfer-encoding" && !isempty(v) && lowercase(v) != "identity"
            has_chunked = true
        end
    end

    if has_chunked
        _queue_http_response!(
            c, 501, "Not Implemented", "text/plain",
            "Transfer-Encoding not supported", "", true,
        )
        return true
    end
    if hdr_end > MCP_MAX_RX_BYTES || content_len > MCP_MAX_RX_BYTES - hdr_end
        _queue_http_response!(
            c, 413, "Payload Too Large", "text/plain", "Request body too large", "", true,
        )
        return true
    end

    total_needed = hdr_end + content_len
    c.rx_len < total_needed && return false

    body_str = content_len > 0 ?
        String(c.rx_buf[(hdr_end + 1):total_needed]) : ""
    _consume_conn_rx!(c, total_needed)

    close_conn = (conn_hdr == "close") || (version == "HTTP/1.0" && conn_hdr != "keep-alive")

    if !_is_localhost_host(host) || !_is_localhost_origin(origin)
        _queue_http_response!(
            c, 403, "Forbidden", "text/plain",
            "Only localhost Host/Origin requests are allowed", "", true,
        )
        return true
    end

    if path == "/health" && method == "GET"
        hjson = json_string(
            j_obj(
                "status" => j_str("ok"),
                "app" => j_str("TestParticleGUI"),
                "port" => j_int(Int64(srv.port)),
            ),
        )
        _queue_http_response!(
            c, 200, "OK", "application/json", hjson, srv.session_id, close_conn,
        )
        return true
    end

    if path != "/mcp"
        _queue_http_response!(
            c, 404, "Not Found", "text/plain", "Not Found", srv.session_id, close_conn,
        )
        return true
    end

    if srv.require_auth
        expected = "bearer " * srv.token
        if !_ascii_ieq_prefix(auth, "bearer ") || ncodeunits(auth) != ncodeunits(expected) ||
                SubString(auth, 8) != srv.token
            _queue_http_response!(
                c, 401, "Unauthorized", "text/plain",
                "Missing or invalid Bearer token", "", close_conn;
                extra_header = "WWW-Authenticate: Bearer",
            )
            return true
        end
    end

    if method == "GET"
        _queue_http_response!(
            c, 405, "Method Not Allowed", "text/plain",
            "Use POST /mcp for MCP JSON-RPC requests", srv.session_id, close_conn;
            extra_header = "Allow: POST, DELETE",
        )
        return true
    elseif method == "DELETE"
        new_sid = _generate_secret_hex()
        isempty(new_sid) || (srv.session_id = new_sid)
        _queue_http_response!(
            c, 200, "OK", "application/json",
            json_string(j_obj("closed" => j_bool(true))), srv.session_id, close_conn,
        )
        return true
    elseif method == "POST"
        code, resp_body = _handle_mcp_jsonrpc!(srv, app, body_str)
        if code == 202
            _queue_http_response!(
                c, 202, "Accepted", "", "", srv.session_id, close_conn,
            )
        else
            _queue_http_response!(
                c, 200, "OK", "application/json", resp_body, srv.session_id, close_conn,
            )
        end
        return true
    end

    _queue_http_response!(
        c, 405, "Method Not Allowed", "text/plain",
        "Unsupported method", srv.session_id, close_conn;
        extra_header = "Allow: POST, DELETE",
    )
    return true
end

function _drain_conn_tx!(c::McpConn)::Bool
    while c.tx_offset < c.tx_len
        io_poll_writable(c.ep) || return true
        rem = c.tx_len - c.tx_offset
        chunk = min(rem, 65536)
        w = io_send_tcp(c.ep, c.tx_buf, c.tx_offset, chunk)
        w < 0 && return false
        w == 0 && return true
        c.tx_offset += w
        c.last_active_ns = time_ns()
    end
    if c.tx_offset >= c.tx_len
        c.tx_offset = 0
        c.tx_len = 0
        if c.close_after_tx
            _reset_mcp_conn!(c)
            return false
        end
    end
    return true
end

function _accept_pending_conns!(srv::McpServer)::Nothing
    while io_has_pending_accept(srv.listener)
        slot = 0
        oldest_idx = 1
        oldest_ts = typemax(UInt64)
        @inbounds for i in 1:MCP_MAX_CONNS
            c = srv.conns[i]
            if !io_is_open(c.ep)
                slot = i
                break
            elseif c.last_active_ns < oldest_ts
                oldest_ts = c.last_active_ns
                oldest_idx = i
            end
        end
        target = slot > 0 ? slot : oldest_idx
        c = srv.conns[target]
        _reset_mcp_conn!(c)
        if io_accept_tcp!(srv.listener, c.ep)
            c.last_active_ns = time_ns()
        else
            break
        end
    end
    return nothing
end

function mcp_server_poll!(srv::McpServer, app::AppState)::Int32
    srv.active || return Int32(0)
    _accept_pending_conns!(srv)

    handled = Int32(0)
    now_ns = UInt64(0)
    @inbounds for i in 1:MCP_MAX_CONNS
        c = srv.conns[i]
        io_is_open(c.ep) || continue
        now_ns == UInt64(0) && (now_ns = time_ns())

        if c.tx_len > 0
            _drain_conn_tx!(c) || continue
        end

        if c.tx_len == 0
            for _ in 1:16
                nr = io_poll_read!(c.ep; timeout_ms = Int32(0))
                if nr < 0
                    _reset_mcp_conn!(c)
                    break
                elseif nr == 0
                    break
                end
                c.last_active_ns = now_ns
                if !_append_conn_rx!(c, nr)
                    _queue_http_response!(
                        c, 413, "Payload Too Large", "text/plain",
                        "Request too large", "", true,
                    )
                    _drain_conn_tx!(c)
                    break
                end
            end

            while io_is_open(c.ep) && c.tx_len == 0 && c.rx_len > 0
                _try_process_http!(srv, app, c) || break
                handled += Int32(1)
                _drain_conn_tx!(c) || break
            end
        end

        if io_is_open(c.ep) && c.tx_len == 0 && c.rx_len == 0 &&
                now_ns > c.last_active_ns &&
                (now_ns - c.last_active_ns) > MCP_IDLE_TIMEOUT_NS
            _reset_mcp_conn!(c)
        end
    end
    return handled
end

function _read_live_agent_discovery(config_dir::String)::Tuple{Bool, UInt16, String}
    dpath = joinpath(config_dir, "agent.json")
    isfile(dpath) || return false, UInt16(0), ""
    raw = try
        read(dpath, String)
    catch
        return false, UInt16(0), ""
    end
    ok, _, val = json_parse(raw)
    (ok && val.kind == J_OBJ) || return false, UInt16(0), ""
    port_i = j_i64_field(val, "port", Int64(0))
    (port_i >= 1 && port_i <= 65535) || return false, UInt16(0), ""
    req_auth = j_bool_field(val, "require_auth", true)
    tok = req_auth ? j_str_field(val, "token", "") : ""
    return true, UInt16(port_i), tok
end

function _parse_http_client_response(
        buf::Vector{UInt8}, len::Int, eof::Bool,
    )::Tuple{Bool, Int, String}
    hdr_end = _find_crlfcrlf(buf, len)
    hdr_end == 0 && return false, 0, ""
    hdr_str = String(buf[1:(hdr_end - 4)])
    lines = split(hdr_str, "\r\n")
    isempty(lines) && return true, 500, ""
    status_parts = split(strip(lines[1]), ' ')
    status = length(status_parts) >= 2 ? something(tryparse(Int, status_parts[2]), 500) : 500
    clen = -1
    for i in 2:length(lines)
        ln = lines[i]
        c_idx = findfirst(':', ln)
        c_idx === nothing && continue
        k = lowercase(String(strip(SubString(ln, 1, prevind(ln, c_idx)))))
        v = String(strip(SubString(ln, nextind(ln, c_idx))))
        if k == "content-length"
            clen = something(tryparse(Int, v), -1)
        end
    end
    if clen >= 0
        clen > len - hdr_end && return false, status, ""
        body = clen > 0 ? String(buf[(hdr_end + 1):(hdr_end + clen)]) : ""
        return true, status, body
    elseif eof
        body = len > hdr_end ? String(buf[(hdr_end + 1):len]) : ""
        return true, status, body
    end
    return false, status, ""
end

function _stdio_forward_http(
        port::UInt16, token::String, body_str::String,
    )::Tuple{Int32, Int, String}
    ep = IOPollEndpoint(; rx_capacity = 65536)
    io_open_tcp!(ep, "127.0.0.1", port; timeout_ms = Int32(300)) ||
        return MCP_FWD_UNREACHABLE, 0, ""
    try
        req_io = IOBuffer()
        write(req_io, "POST /mcp HTTP/1.1\r\n")
        write(req_io, "Host: 127.0.0.1:")
        print(req_io, port)
        write(req_io, "\r\nContent-Type: application/json\r\n")
        write(req_io, "Accept: application/json, text/event-stream\r\n")
        isempty(token) || write(req_io, "Authorization: Bearer " * token * "\r\n")
        write(req_io, "Content-Length: ")
        print(req_io, ncodeunits(body_str))
        write(req_io, "\r\nConnection: close\r\n\r\n")
        write(req_io, body_str)
        req_bytes = take!(req_io)

        off = 0
        tot = length(req_bytes)
        deadline_tx = time_ns() + UInt64(5_000_000_000)
        while off < tot && time_ns() < deadline_tx
            if io_poll_writable(ep)
                w = io_send_tcp(ep, req_bytes, off, tot - off)
                w < 0 && return MCP_FWD_SEND_FAILED, 0, ""
                off += w
            else
                sleep(0.002)
            end
        end
        off < tot && return MCP_FWD_SEND_FAILED, 0, ""

        rx = UInt8[]
        deadline_rx = time_ns() + UInt64(30_000_000_000)
        eof = false
        while time_ns() < deadline_rx
            nr = io_poll_read!(ep; timeout_ms = Int32(0))
            if nr > 0
                old_n = length(rx)
                resize!(rx, old_n + nr)
                @inbounds for i in 1:nr
                    rx[old_n + i] = ep.rx_buf[i]
                end
            elseif nr < 0
                eof = true
            end
            done, status, resp_body = _parse_http_client_response(rx, length(rx), eof)
            done && return MCP_FWD_OK, status, resp_body
            eof && return MCP_FWD_RECV_FAILED, 0, ""
            nr == 0 && sleep(0.002)
        end
        return MCP_FWD_RECV_FAILED, 0, ""
    finally
        io_close!(ep)
    end
end

function _extract_jsonrpc_id(clean::String)::Tuple{Bool, JsonVal}
    ok, _, req = json_parse(clean)
    (ok && req.kind == J_OBJ) || return true, j_null()
    method = j_str_field(req, "method", "")
    has_id = j_has(req, "id")
    (!has_id || startswith(method, "notifications/")) && return false, j_null()
    return true, j_get(req, "id")
end

function _process_stdio_line!(
        line::String,
        headless_box::Vector{AppState},
        config_dir::String;
        scenario::Int32 = Int32(SCENARIO_DIPOLE),
        theme_preset::Int32 = THEME_DARK,
    )::Tuple{Bool, String}
    clean = String(strip(line))
    isempty(clean) && return false, ""

    found, port, tok = _read_live_agent_discovery(config_dir)
    if found
        outcome, status, resp_body = _stdio_forward_http(port, tok, clean)
        if outcome == MCP_FWD_OK
            status == 202 && return false, ""
            status == 200 && return true, String(strip(resp_body))
            wants_reply, id_val = _extract_jsonrpc_id(clean)
            wants_reply || return false, ""
            detail = String(strip(resp_body))
            msg = isempty(detail) ?
                ("Live GUI MCP server returned HTTP " * string(status)) :
                ("Live GUI MCP server returned HTTP " * string(status) * ": " * detail)
            return true, _jsonrpc_err(id_val, -32000, msg)
        elseif outcome == MCP_FWD_SEND_FAILED || outcome == MCP_FWD_RECV_FAILED
            wants_reply, id_val = _extract_jsonrpc_id(clean)
            wants_reply || return false, ""
            msg = outcome == MCP_FWD_SEND_FAILED ?
                "Failed while sending request to live GUI MCP server; " *
                "request was not replayed." :
                "Timed out or lost connection waiting for live GUI MCP server; " *
                "request was not replayed."
            return true, _jsonrpc_err(id_val, -32000, msg)
        end
    end

    if isempty(headless_box)
        push!(headless_box, AppState(; scenario = scenario, theme_preset = theme_preset))
    end
    app = headless_box[1]
    code, resp_body = _handle_mcp_jsonrpc!(app.mcp, app, clean)
    code == 202 && return false, ""
    return true, resp_body
end

function _stdio_read_line()::Tuple{Bool, String}
    buf = UInt8[]
    eof_hit = false
    while true
        ch = ccall(:getchar, Cint, ())
        if ch < Cint(0)
            eof_hit = true
            break
        end
        b = UInt8(ch & Cint(0xff))
        b == UInt8('\n') && break
        b == UInt8('\r') || push!(buf, b)
    end
    return eof_hit, String(buf)
end

function _stdio_write_line(s::String)::Nothing
    ccall(:puts, Cint, (Cstring,), s)
    ccall(:fflush, Cint, (Ptr{Cvoid},), C_NULL)
    return nothing
end

function run_mcp_stdio(;
        scenario::Int32 = Int32(SCENARIO_DIPOLE),
        theme_preset::Int32 = THEME_DARK,
        config_dir::String = _default_agent_config_dir(),
    )::Cint
    headless_box = AppState[]
    while true
        eof_hit, raw_line = _stdio_read_line()
        if !isempty(raw_line)
            emit, resp = _process_stdio_line!(
                raw_line, headless_box, config_dir;
                scenario = scenario, theme_preset = theme_preset,
            )
            if emit && !isempty(resp)
                _stdio_write_line(resp)
            end
        end
        eof_hit && break
    end
    return Cint(0)
end
