# Agent undo snapshots, MCP server state, and local config/discovery persistence.

const MCP_DEFAULT_PORT = UInt16(47321)
const MCP_MAX_CONNS = 8
const MCP_MAX_RX_BYTES = 4 * 1024 * 1024
const MCP_TX_INIT_CAP = 65536
const MCP_CONN_RX_INIT = 65536

function copy_sim_params(p::SimParams)::SimParams
    return SimParams(
        p.scenario, p.solver, p.species, p.p1, p.p2, p.p3, p.p4,
        p.show_full, p.show_gc, p.show_guides,
    )
end

function copy_custom_config(c::CustomConfig)::CustomConfig
    return CustomConfig(
        c.relativistic, c.ic_mode, c.x0, c.y0, c.z0, c.vx0, c.vy0, c.vz0,
        c.ek_ev, c.pitch_deg, c.azim_deg, c.species_idx, c.q_c, c.m_kg,
        c.t_end, c.steps_per_gyro, c.max_nt,
    )
end

struct AgentSnapshot
    label::String
    setup_mode::Int32
    params::SimParams
    custom::CustomConfig
    solver_cfg::SolverConfig
    bc::BoundaryConfig
    particles::Vector{ParticleSpec}
    selected_particle::Int32
    field_source::Int32
    preset_field_idx::Int32
    code_str::String
    file_path::String
    interp_order::Int32
end

mutable struct McpConn
    ep::IOPollEndpoint
    rx_buf::Vector{UInt8}
    rx_len::Int
    tx_buf::Vector{UInt8}
    tx_offset::Int
    tx_len::Int
    close_after_tx::Bool
    last_active_ns::UInt64
end

function McpConn()
    return McpConn(
        IOPollEndpoint(; rx_capacity = MCP_CONN_RX_INIT),
        Vector{UInt8}(undef, MCP_CONN_RX_INIT),
        0,
        Vector{UInt8}(undef, MCP_TX_INIT_CAP),
        0,
        0,
        false,
        UInt64(0),
    )
end

mutable struct McpServer
    listener::IOPollEndpoint
    conns::Vector{McpConn}
    port::UInt16
    active::Bool
    require_auth::Bool
    token::String
    session_id::String
    request_count::Int64
    last_client_ns::UInt64
    last_error::String
    config_dir::String
    discovery_path::String
    status_url_str::String
    status_stats_str::String
    token_preview_str::String
end

function _default_agent_config_dir()::String
    home = get(ENV, "HOME", get(ENV, "USERPROFILE", ""))
    if !isempty(home)
        return joinpath(home, ".testparticle-gui")
    end
    local_app = get(ENV, "LOCALAPPDATA", "")
    if !isempty(local_app)
        return joinpath(local_app, "TestParticleGUI")
    end
    return joinpath(pwd(), ".testparticle-gui")
end

@inline function _splitmix64(x::UInt64)::UInt64
    z = x + UInt64(0x9e3779b97f4a7c15)
    z = (z ⊻ (z >> 30)) * UInt64(0xbf58476d1ce4e5b9)
    z = (z ⊻ (z >> 27)) * UInt64(0x94d049bb133111eb)
    return z ⊻ (z >> 31)
end

function _append_hex_u64!(buf::Vector{UInt8}, off::Int, v::UInt64)::Nothing
    @inbounds for k in 0:15
        nib = UInt8((v >> ((15 - k) * 4)) & UInt64(0x0f))
        buf[off + k] = nib < 0x0a ? UInt8('0') + nib : UInt8('a') + (nib - 0x0a)
    end
    return nothing
end

function _generate_secret_hex()::String
    s1 = time_ns() ⊻ (UInt64(getpid()) * UInt64(0x9e3779b97f4a7c15))
    s2 = s1 ⊻ UInt64(objectid(Vector{UInt8}(undef, 1)))
    if !Sys.iswindows() && isfile("/dev/urandom")
        try
            raw = open("/dev/urandom", "r") do io
                read(io, 16)
            end
            if length(raw) == 16
                out = Vector{UInt8}(undef, 32)
                @inbounds for i in 1:16
                    b = raw[i]
                    hi = (b >> 4) & 0x0f
                    lo = b & 0x0f
                    out[2 * i - 1] = hi < 0x0a ? UInt8('0') + hi : UInt8('a') + (hi - 0x0a)
                    out[2 * i] = lo < 0x0a ? UInt8('0') + lo : UInt8('a') + (lo - 0x0a)
                end
                return String(out)
            end
        catch
        end
    end
    w1 = _splitmix64(s1)
    w2 = _splitmix64(s2 ⊻ time_ns())
    out = Vector{UInt8}(undef, 32)
    _append_hex_u64!(out, 1, w1)
    _append_hex_u64!(out, 17, w2)
    return String(out)
end

function _mask_token_preview(tok::String)::String
    n = ncodeunits(tok)
    n <= 8 && return isempty(tok) ? "(none)" : "****"
    return "Bearer " * SubString(tok, 1, 6) * "..." * SubString(tok, n - 3, n)
end

function _update_mcp_status_strings!(srv::McpServer)::Nothing
    if srv.active
        srv.status_url_str = "http://127.0.0.1:" * string(srv.port) * "/mcp"
    else
        srv.status_url_str = "Inactive (default port " * string(MCP_DEFAULT_PORT) * ")"
    end
    auth_str = srv.require_auth ? "Token required" : "No auth (open localhost)"
    srv.status_stats_str = "Requests: " * string(srv.request_count) * "  |  " * auth_str
    srv.token_preview_str = srv.require_auth ? _mask_token_preview(srv.token) : "Disabled"
    return nothing
end

function McpServer(; config_dir::String = _default_agent_config_dir())
    conns = McpConn[McpConn() for _ in 1:MCP_MAX_CONNS]
    srv = McpServer(
        IOPollEndpoint(; rx_capacity = 256),
        conns,
        UInt16(0),
        false,
        true,
        "",
        "",
        Int64(0),
        UInt64(0),
        "",
        config_dir,
        "",
        "",
        "",
        "",
    )
    _update_mcp_status_strings!(srv)
    return srv
end

function _ensure_dir(dir::String)::Bool
    isempty(dir) && return false
    isdir(dir) && return true
    return try
        mkpath(dir)
        isdir(dir)
    catch
        false
    end
end

function save_agent_token!(config_dir::String, token::String)::Bool
    _ensure_dir(config_dir) || return false
    tok_path = joinpath(config_dir, "agent_token")
    return try
        open(tok_path, "w") do io
            write(io, token)
        end
        if !Sys.iswindows()
            try
                chmod(tok_path, 0o600)
            catch
            end
        end
        true
    catch
        false
    end
end

function load_or_create_agent_token(config_dir::String)::String
    tok_path = joinpath(config_dir, "agent_token")
    if isfile(tok_path)
        existing = try
            String(strip(read(tok_path, String)))
        catch
            ""
        end
        if length(existing) >= 16
            return existing
        end
    end
    tok = _generate_secret_hex()
    save_agent_token!(config_dir, tok)
    return tok
end

function load_agent_prefs(config_dir::String)::Tuple{Bool, Bool, UInt16}
    cfg_path = joinpath(config_dir, "agent_config.json")
    isfile(cfg_path) || return false, true, MCP_DEFAULT_PORT
    raw = try
        read(cfg_path, String)
    catch
        return false, true, MCP_DEFAULT_PORT
    end
    ok, _, val = json_parse(raw)
    (ok && val.kind == J_OBJ) || return false, true, MCP_DEFAULT_PORT
    auto_start = j_bool_field(val, "auto_start", false)
    require_auth = j_bool_field(val, "require_auth", true)
    port_i = j_i64_field(val, "port", Int64(MCP_DEFAULT_PORT))
    port = (port_i >= 0 && port_i <= 65535) ? UInt16(port_i) : MCP_DEFAULT_PORT
    return auto_start, require_auth, port
end

function save_agent_prefs!(
        config_dir::String,
        auto_start::Bool,
        require_auth::Bool,
        port::UInt16,
    )::Bool
    _ensure_dir(config_dir) || return false
    cfg_path = joinpath(config_dir, "agent_config.json")
    obj = j_obj(
        "auto_start" => j_bool(auto_start),
        "require_auth" => j_bool(require_auth),
        "port" => j_int(Int64(port)),
    )
    return try
        open(cfg_path, "w") do io
            write(io, json_string(obj))
            write(io, UInt8('\n'))
        end
        true
    catch
        false
    end
end

function _write_agent_discovery!(srv::McpServer)::Bool
    srv.active || return false
    _ensure_dir(srv.config_dir) || return false
    dpath = joinpath(srv.config_dir, "agent.json")
    url = "http://127.0.0.1:" * string(srv.port) * "/mcp"
    obj = j_obj(
        "pid" => j_int(Int64(getpid())),
        "port" => j_int(Int64(srv.port)),
        "url" => j_str(url),
        "require_auth" => j_bool(srv.require_auth),
        "token" => j_str(srv.require_auth ? srv.token : ""),
    )
    return try
        open(dpath, "w") do io
            write(io, json_string(obj))
            write(io, UInt8('\n'))
        end
        if !Sys.iswindows()
            try
                chmod(dpath, 0o600)
            catch
            end
        end
        srv.discovery_path = dpath
        true
    catch
        false
    end
end

function _remove_agent_discovery!(srv::McpServer)::Nothing
    dpath = srv.discovery_path
    if !isempty(dpath) && isfile(dpath)
        try
            rm(dpath; force = true)
        catch
        end
    end
    srv.discovery_path = ""
    return nothing
end
