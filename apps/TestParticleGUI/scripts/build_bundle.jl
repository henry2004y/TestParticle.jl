using JuliaC
using TOML

const GUI_ROOT = normpath(joinpath(@__DIR__, ".."))
const APP_DISPLAY_NAME = "TestParticleGUI"
const APP_BUNDLE_ID = "io.github.henry2004y.testparticlegui"
const ICON_PNG_PATH = joinpath(GUI_ROOT, "assets", "icon.png")
const ICON_ICO_PATH = joinpath(GUI_ROOT, "assets", "icon.ico")

function _parse_args(args::Vector{String})
    output_dir = joinpath(GUI_ROOT, "build", "dist")
    exe_name = "testparticle-gui"
    cpu_target = nothing
    archive = false
    skip_smoke = false

    for arg in args
        if startswith(arg, "--output-dir=")
            output_dir = abspath(arg[14:end])
        elseif startswith(arg, "--name=")
            exe_name = arg[8:end]
        elseif startswith(arg, "--cpu-target=")
            cpu_target = arg[14:end]
        elseif arg == "--archive"
            archive = true
        elseif arg == "--skip-smoke"
            skip_smoke = true
        else
            error("Unknown option: $arg")
        end
    end

    return (; output_dir, exe_name, cpu_target, archive, skip_smoke)
end

function _platform_tag()::String
    os_tag = Sys.iswindows() ? "windows" : (Sys.isapple() ? "macos" : "linux")
    return "$(os_tag)-$(Sys.ARCH)"
end

function _stage_app_copy!(dst_dir::String)
    cp(joinpath(GUI_ROOT, "Project.toml"), joinpath(dst_dir, "Project.toml"); force = true)
    cp(joinpath(GUI_ROOT, "src"), joinpath(dst_dir, "src"); force = true)
    open(joinpath(dst_dir, "LocalPreferences.toml"), "w") do io
        println(io, "[Strata]")
        println(io, "lib_source = \"system\"")
    end
    return nothing
end

function _probe_strata_assets()
    probe_expr = """
    using Pkg
    Pkg.instantiate(; io = devnull)
    using Strata
    println("STRATA_DIR=", pkgdir(Strata))
    println("SDL_PATH=", Strata.SDL2_jll.libsdl2_path)
    for d in Strata.SDL2_jll.LIBPATH_list
        println("LIB_DIR=", d)
    end
    """
    cmd = addenv(
        `$(Base.julia_cmd()) --startup-file=no --project=$GUI_ROOT -e $probe_expr`,
        "JULIA_LOAD_PATH" => nothing,
    )
    out = read(cmd, String)

    strata_dir = ""
    sdl_path = ""
    lib_dirs = String[]

    for raw in eachline(IOBuffer(out))
        line = strip(raw)
        if startswith(line, "STRATA_DIR=")
            strata_dir = String(line[12:end])
        elseif startswith(line, "SDL_PATH=")
            sdl_path = String(line[10:end])
        elseif startswith(line, "LIB_DIR=")
            d = String(line[9:end])
            isempty(d) || (d in lib_dirs) || push!(lib_dirs, d)
        end
    end

    isdir(strata_dir) || error("Could not locate Strata package directory")
    return (; strata_dir, sdl_path, lib_dirs)
end

function _bake_strata_atlas!(bundle_dir::String, strata_dir::String)
    fonts_src = joinpath(strata_dir, "assets", "fonts")
    reg_ttf = joinpath(fonts_src, "DejaVuSans.ttf")
    mono_ttf = joinpath(fonts_src, "DejaVuSansMono.ttf")
    isfile(reg_ttf) || error("Missing bundled DejaVuSans.ttf in $fonts_src")
    fonts_dst = joinpath(bundle_dir, "assets", "fonts")
    mkpath(fonts_dst)
    out_atlas = joinpath(fonts_dst, "strata_atlas.tpfa")

    bake_expr = """
    using Strata
    using TestParticleGUI
    reg = $(repr(reg_ttf))
    mono = $(repr(mono_ttf))
    out = $(repr(out_atlas))
    meta, pixels = Strata.bake_atlas(
        reg, 40, TestParticleGUI.PHYSICS_EXTRA_CHARSET;
        atlas_size = 1536,
        mono_path = isfile(mono) ? mono : "",
        bold_path = "",
        fallback_path = reg,
    )
    TestParticleGUI.write_baked_atlas(out, meta, pixels)
    println("BAKED_BYTES=", filesize(out))
    """
    cmd = addenv(
        `$(Base.julia_cmd()) --startup-file=no --project=$GUI_ROOT -e $bake_expr`,
        "JULIA_LOAD_PATH" => nothing,
    )
    run(cmd)
    isfile(out_atlas) || error("Failed to bake SDF font atlas: $out_atlas")

    lic_src = joinpath(fonts_src, "LICENSE")
    isfile(lic_src) && cp(lic_src, joinpath(fonts_dst, "LICENSE"); force = true)
    return nothing
end

function _stage_windows_jll_dlls!(
        bundle_dir::String,
        sdl_path::String,
        lib_dirs::Vector{String},
    )
    bin_dir = joinpath(bundle_dir, "bin")
    mkpath(bin_dir)
    julia_bin = normpath(Sys.BINDIR)

    isfile(sdl_path) || error("Missing JLL DLL: $sdl_path")
    cp(sdl_path, joinpath(bin_dir, basename(sdl_path)); force = true)

    for d in lib_dirs
        isdir(d) || continue
        normpath(d) == julia_bin && continue
        for fn in readdir(d)
            endswith(lowercase(fn), ".dll") || continue
            src = joinpath(d, fn)
            dst = joinpath(bin_dir, fn)
            isfile(src) && !isfile(dst) && cp(src, dst; force = true)
        end
    end
    return nothing
end

_macos_is_system_dylib(p::String)::Bool =
    startswith(p, "/System/") || startswith(p, "/usr/lib/")

function _macos_otool_deps(path::String)::Vector{String}
    out = read(`otool -L $path`, String)
    deps = String[]
    first_line = true
    for raw in eachline(IOBuffer(out))
        if first_line
            first_line = false
            continue
        end
        s = strip(raw)
        isempty(s) && continue
        idx = findfirst(" (", s)
        dep = idx === nothing ? String(s) : String(rstrip(s[1:prevind(s, first(idx))]))
        isempty(dep) || push!(deps, dep)
    end
    return deps
end

function _macos_resolve_dylib(
        dep::String,
        src_dir::String,
        search_dirs::Vector{String},
    )::String
    name = basename(dep)
    isempty(name) && return ""
    for d in search_dirs
        cand = joinpath(d, name)
        isfile(cand) && return cand
    end
    cand_local = joinpath(src_dir, name)
    isfile(cand_local) && return cand_local
    isabspath(dep) && isfile(dep) && return dep
    return ""
end

function _stage_macos_dylibs!(
        bundle_dir::String,
        sdl_path::String,
        lib_dirs::Vector{String},
    )
    lib_dir = joinpath(bundle_dir, "lib")
    mkpath(lib_dir)

    seeds = Tuple{String, String}[
        ("libSDL2-2.0.0.dylib", sdl_path),
    ]
    staged = Dict{String, String}()
    rewrites = Dict{String, Vector{Tuple{String, String}}}()
    queue = copy(seeds)

    while !isempty(queue)
        target_name, src_path = popfirst!(queue)
        haskey(staged, target_name) && continue
        isfile(src_path) || error("macOS dylib not found for $target_name: $src_path")
        dst = joinpath(lib_dir, target_name)
        rm(dst; force = true)
        cp(src_path, dst; force = true, follow_symlinks = true)
        chmod(dst, 0o755)
        staged[target_name] = dst

        src_dir = dirname(src_path)
        item_rewrites = Tuple{String, String}[]
        for dep in _macos_otool_deps(src_path)
            _macos_is_system_dylib(dep) && continue
            dep_name = basename(dep)
            (isempty(dep_name) || dep_name == target_name) && continue
            dep_src = _macos_resolve_dylib(dep, src_dir, lib_dirs)
            isempty(dep_src) && continue
            same_file = try
                realpath(dep_src) == realpath(src_path)
            catch
                false
            end
            same_file && continue
            haskey(staged, dep_name) || push!(queue, (dep_name, dep_src))
            new_dep = "@loader_path/" * dep_name
            if dep != new_dep && !any(p -> p[1] == dep, item_rewrites)
                push!(item_rewrites, (dep, new_dep))
            end
        end
        rewrites[target_name] = item_rewrites
    end

    for target_name in sort!(collect(keys(staged)))
        dst = staged[target_name]
        args = String["-id", "@rpath/" * target_name]
        for (old_p, new_p) in get(rewrites, target_name, Tuple{String, String}[])
            push!(args, "-change", old_p, new_p)
        end
        push!(args, dst)
        run(`install_name_tool $args`)
        run(`codesign --force --sign - $dst`)
    end

    return nothing
end

function _package_version()::String
    proj = TOML.parsefile(joinpath(GUI_ROOT, "Project.toml"))
    return String(proj["version"])
end

_xml_escape(s::AbstractString)::String =
    replace(s, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;", "'" => "&apos;")

function _write_macos_info_plist!(contents_dir::String, exe_name::String, version::String)
    plist_path = joinpath(contents_dir, "Info.plist")
    open(plist_path, "w") do io
        println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
        println(
            io,
            "<!DOCTYPE plist PUBLIC \"-//Apple//DTD PLIST 1.0//EN\" \"http://www.apple.com/DTDs/PropertyList-1.0.dtd\">",
        )
        println(io, "<plist version=\"1.0\">")
        println(io, "<dict>")
        println(io, "    <key>CFBundleName</key>")
        println(io, "    <string>$(_xml_escape(APP_DISPLAY_NAME))</string>")
        println(io, "    <key>CFBundleDisplayName</key>")
        println(io, "    <string>$(_xml_escape(APP_DISPLAY_NAME))</string>")
        println(io, "    <key>CFBundleIdentifier</key>")
        println(io, "    <string>$(_xml_escape(APP_BUNDLE_ID))</string>")
        println(io, "    <key>CFBundleExecutable</key>")
        println(io, "    <string>$(_xml_escape(exe_name))</string>")
        println(io, "    <key>CFBundleIconFile</key>")
        println(io, "    <string>$(_xml_escape(APP_DISPLAY_NAME))</string>")
        println(io, "    <key>CFBundlePackageType</key>")
        println(io, "    <string>APPL</string>")
        println(io, "    <key>CFBundleShortVersionString</key>")
        println(io, "    <string>$(_xml_escape(version))</string>")
        println(io, "    <key>CFBundleVersion</key>")
        println(io, "    <string>$(_xml_escape(version))</string>")
        println(io, "    <key>LSMinimumSystemVersion</key>")
        println(io, "    <string>12.0</string>")
        println(io, "    <key>NSHighResolutionCapable</key>")
        println(io, "    <true/>")
        println(io, "    <key>NSPrincipalClass</key>")
        println(io, "    <string>NSApplication</string>")
        println(io, "</dict>")
        println(io, "</plist>")
    end
    return nothing
end

function _build_macos_icns!(resources_dir::String)
    isfile(ICON_PNG_PATH) || error("Missing macOS icon source PNG: $ICON_PNG_PATH")
    mkpath(resources_dir)
    icns_path = joinpath(resources_dir, "$(APP_DISPLAY_NAME).icns")
    mktempdir() do tmp
        iconset_dir = joinpath(tmp, "$(APP_DISPLAY_NAME).iconset")
        mkpath(iconset_dir)
        specs = (
            (16, "icon_16x16.png"),
            (32, "icon_16x16@2x.png"),
            (32, "icon_32x32.png"),
            (64, "icon_32x32@2x.png"),
            (128, "icon_128x128.png"),
            (256, "icon_128x128@2x.png"),
            (256, "icon_256x256.png"),
            (512, "icon_256x256@2x.png"),
            (512, "icon_512x512.png"),
            (1024, "icon_512x512@2x.png"),
        )
        for (px, fname) in specs
            out_png = joinpath(iconset_dir, fname)
            run(pipeline(`sips -z $px $px -s format png $ICON_PNG_PATH --out $out_png`; stdout = devnull))
        end
        run(`iconutil -c icns $iconset_dir -o $icns_path`)
    end
    isfile(icns_path) || error("Failed to generate macOS .icns icon: $icns_path")
    return nothing
end

function _sign_and_verify_macos_app!(
        app_dir::String,
        exe_path::String,
        contents_dir::String,
    )
    icns_path = joinpath(contents_dir, "Resources", "$(APP_DISPLAY_NAME).icns")
    isfile(icns_path) || error("Expected macOS icon missing before signing: $icns_path")

    run(`codesign --force --sign - --timestamp=none $exe_path`)
    run(`codesign --force --sign - --timestamp=none $app_dir`)
    run(`codesign --verify --strict --verbose=2 $app_dir`)

    lib_dir = joinpath(contents_dir, "lib")
    inspect_targets = String[
        exe_path,
        joinpath(lib_dir, "libSDL2-2.0.0.dylib"),
    ]
    for path in inspect_targets
        isfile(path) || error("Expected macOS binary missing for otool verification: $path")
        for dep in _macos_otool_deps(path)
            _macos_is_system_dylib(dep) && continue
            bad = startswith(dep, "/Users/") ||
                startswith(dep, "/opt/homebrew/") ||
                startswith(dep, "/usr/local/") ||
                occursin("/artifacts/", dep)
            bad && error("Non-portable macOS library dependency in $path: $dep")
        end
    end
    return nothing
end

function _compile_windows_icon_resource(tmp_dir::String)::String
    isfile(ICON_ICO_PATH) || error("Missing Windows icon ICO: $ICON_ICO_PATH")
    cc = JuliaC.get_compiler_cmd()
    cc_bin = dirname(cc.exec[1])
    windres = joinpath(cc_bin, "windres.exe")
    isfile(windres) || (windres = something(Sys.which("windres"), ""))
    isempty(windres) && error("Could not locate windres.exe for Windows icon embedding")

    cp(ICON_ICO_PATH, joinpath(tmp_dir, "app.ico"); force = true)
    open(joinpath(tmp_dir, "app.rc"), "w") do io
        println(io, "1 ICON \"app.ico\"")
    end
    res_obj = joinpath(tmp_dir, "app.res")
    path_env = cc_bin * ";" * get(ENV, "PATH", "")
    cmd = addenv(Cmd(`$windres -O coff -i app.rc -o app.res`; dir = tmp_dir), "PATH" => path_env)
    run(cmd)
    isfile(res_obj) || error("windres failed to produce icon resource: $res_obj")
    return res_obj
end

function _build_windows_launcher!(bundle_dir::String, exe_name::String, icon_res::String)
    launcher_path = joinpath(bundle_dir, "$(APP_DISPLAY_NAME).exe")
    c_src = """
    #define WIN32_LEAN_AND_MEAN
    #include <windows.h>
    #include <stdlib.h>
    #include <string.h>
    #include <wchar.h>

    static void show_error(const wchar_t *msg) {
        MessageBoxW(NULL, msg, L"TestParticleGUI", MB_OK | MB_ICONERROR);
    }

    int WINAPI wWinMain(HINSTANCE hInstance, HINSTANCE hPrevInstance,
                        PWSTR pCmdLine, int nCmdShow) {
        (void)hInstance;
        (void)hPrevInstance;
        (void)nCmdShow;

        const DWORD buf_len = 32768;
        wchar_t *dir = (wchar_t *)malloc((size_t)buf_len * sizeof(wchar_t));
        if (!dir) {
            show_error(L"Out of memory while locating TestParticleGUI.");
            return 1;
        }

        DWORD len = GetModuleFileNameW(NULL, dir, buf_len);
        if (len == 0 || len >= buf_len) {
            free(dir);
            show_error(L"Failed to resolve TestParticleGUI executable path.");
            return 1;
        }

        while (len > 0 && dir[len - 1] != L'\\\\' && dir[len - 1] != L'/') {
            len--;
        }
        dir[len] = L'\\0';

        const wchar_t *rel = L"bin\\\\$(exe_name).exe";
        size_t dir_len = wcslen(dir);
        size_t rel_len = wcslen(rel);
        wchar_t *target = (wchar_t *)malloc((dir_len + rel_len + 1) * sizeof(wchar_t));
        if (!target) {
            free(dir);
            show_error(L"Out of memory while building launcher path.");
            return 1;
        }
        memcpy(target, dir, dir_len * sizeof(wchar_t));
        memcpy(target + dir_len, rel, (rel_len + 1) * sizeof(wchar_t));
        free(dir);

        DWORD attrs = GetFileAttributesW(target);
        if (attrs == INVALID_FILE_ATTRIBUTES || (attrs & FILE_ATTRIBUTE_DIRECTORY)) {
            free(target);
            show_error(L"Could not find bin\\\\$(exe_name).exe.\\n\\nPlease extract the entire .zip archive before running TestParticleGUI.exe.");
            return 1;
        }

        size_t target_len = wcslen(target);
        size_t extra_len = (pCmdLine && pCmdLine[0] != L'\\0') ? (1 + wcslen(pCmdLine)) : 0;
        size_t cmd_cap = 1 + target_len + 1 + extra_len + 1;
        wchar_t *cmdline = (wchar_t *)malloc(cmd_cap * sizeof(wchar_t));
        if (!cmdline) {
            free(target);
            show_error(L"Out of memory while building command line.");
            return 1;
        }

        size_t pos = 0;
        cmdline[pos++] = L'"';
        memcpy(cmdline + pos, target, target_len * sizeof(wchar_t));
        pos += target_len;
        cmdline[pos++] = L'"';
        if (extra_len > 0) {
            cmdline[pos++] = L' ';
            memcpy(cmdline + pos, pCmdLine, (extra_len - 1) * sizeof(wchar_t));
            pos += extra_len - 1;
        }
        cmdline[pos] = L'\\0';

        STARTUPINFOW si;
        ZeroMemory(&si, sizeof(si));
        si.cb = sizeof(si);
        PROCESS_INFORMATION pi;
        ZeroMemory(&pi, sizeof(pi));

        if (!CreateProcessW(target, cmdline, NULL, NULL, FALSE,
                            CREATE_NO_WINDOW, NULL, NULL, &si, &pi)) {
            free(cmdline);
            free(target);
            show_error(L"Failed to start bin\\\\$(exe_name).exe.\\n\\nPlease extract the entire .zip archive before running TestParticleGUI.exe.");
            return 1;
        }

        free(cmdline);
        free(target);

        WaitForSingleObject(pi.hProcess, INFINITE);
        DWORD exit_code = 1;
        GetExitCodeProcess(pi.hProcess, &exit_code);
        CloseHandle(pi.hProcess);
        CloseHandle(pi.hThread);
        return (int)exit_code;
    }
    """

    mktempdir() do tmp
        src_path = joinpath(tmp, "launcher.c")
        open(src_path, "w") do io
            write(io, c_src)
        end
        cc = JuliaC.get_compiler_cmd()
        run(`$cc -O2 -Wall -Wextra -mwindows -municode $src_path $icon_res -o $launcher_path`)
    end
    isfile(launcher_path) || error("Failed to build Windows GUI launcher: $launcher_path")
    return nothing
end

function _stage_linux_icon!(bundle_dir::String)
    isfile(ICON_PNG_PATH) || error("Missing Linux icon PNG: $ICON_PNG_PATH")
    assets_dir = joinpath(bundle_dir, "assets")
    mkpath(assets_dir)
    cp(ICON_PNG_PATH, joinpath(assets_dir, "icon.png"); force = true)
    return nothing
end

function _write_linux_launcher!(bundle_dir::String, exe_name::String)
    launcher = joinpath(bundle_dir, APP_DISPLAY_NAME)
    open(launcher, "w") do io
        println(io, "#!/usr/bin/env bash")
        println(io, "set -euo pipefail")
        println(io, "SOURCE=\"\${BASH_SOURCE[0]}\"")
        println(io, "while [ -L \"\$SOURCE\" ]; do")
        println(io, "    DIR=\"\$(cd -P \"\$(dirname \"\$SOURCE\")\" && pwd)\"")
        println(io, "    SOURCE=\"\$(readlink \"\$SOURCE\")\"")
        println(io, "    [[ \"\$SOURCE\" != /* ]] && SOURCE=\"\$DIR/\$SOURCE\"")
        println(io, "done")
        println(io, "DIR=\"\$(cd -P \"\$(dirname \"\$SOURCE\")\" && pwd)\"")
        println(io, "data_dir=\"\${XDG_DATA_HOME:-\$HOME/.local/share}\"")
        println(io, "desktop_file=\"\$data_dir/applications/$(exe_name).desktop\"")
        println(io, "icon_dest=\"\$data_dir/icons/hicolor/512x512/apps/$(exe_name).png\"")
        println(io, "if [ \"\${1:-}\" = \"--install-desktop\" ]; then")
        println(io, "    mkdir -p \"\$(dirname \"\$desktop_file\")\" \"\$(dirname \"\$icon_dest\")\"")
        println(io, "    cp -f \"\$DIR/assets/icon.png\" \"\$icon_dest\"")
        println(io, "    cat > \"\$desktop_file\" <<EOF")
        println(io, "[Desktop Entry]")
        println(io, "Type=Application")
        println(io, "Name=$(APP_DISPLAY_NAME)")
        println(io, "Comment=Interactive charged particle tracing GUI (TestParticle.jl)")
        println(io, "Exec=\"\$DIR/$(APP_DISPLAY_NAME)\"")
        println(io, "Icon=$(exe_name)")
        println(io, "Terminal=false")
        println(io, "Categories=Science;Physics;Education;")
        println(io, "StartupWMClass=$(APP_DISPLAY_NAME)")
        println(io, "EOF")
        println(io, "    if command -v update-desktop-database >/dev/null 2>&1; then")
        println(io, "        update-desktop-database \"\$(dirname \"\$desktop_file\")\" >/dev/null 2>&1 || true")
        println(io, "    fi")
        println(io, "    echo \"Installed desktop entry: \$desktop_file\"")
        println(io, "    exit 0")
        println(io, "fi")
        println(io, "if [ \"\${1:-}\" = \"--uninstall-desktop\" ]; then")
        println(io, "    rm -f \"\$desktop_file\" \"\$icon_dest\"")
        println(io, "    if command -v update-desktop-database >/dev/null 2>&1; then")
        println(io, "        update-desktop-database \"\$(dirname \"\$desktop_file\")\" >/dev/null 2>&1 || true")
        println(io, "    fi")
        println(io, "    echo \"Removed desktop entry: \$desktop_file\"")
        println(io, "    exit 0")
        println(io, "fi")
        println(
            io,
            "ldconfig_bin=\"\$(command -v ldconfig 2>/dev/null || ([ -x /sbin/ldconfig ] && echo /sbin/ldconfig) || true)\"",
        )
        println(io, "if [ -n \"\$ldconfig_bin\" ]; then")
        println(io, "    ldcache=\"\$(\"\$ldconfig_bin\" -p 2>/dev/null || true)\"")
        println(io, "    missing=()")
        println(
            io,
            "    grep -Fq 'libSDL2-2.0.so.0' <<< \"\$ldcache\" || missing+=(\"libsdl2-2.0-0\")",
        )
        println(io, "    if [ \${#missing[@]} -gt 0 ]; then")
        println(
            io,
            "        echo \"Warning: missing system libraries in ldconfig cache: \${missing[*]}.\" >&2",
        )
        println(
            io,
            "        echo \"Install on Debian/Ubuntu: sudo apt-get install -y \${missing[*]}\" >&2",
        )
        println(io, "    fi")
        println(io, "fi")
        println(io, "exec \"\$DIR/bin/$(exe_name)\" \"\$@\"")
    end
    chmod(launcher, 0o755)
    return nothing
end

function _write_bundle_readme!(bundle_dir::String, exe_name::String)
    open(joinpath(bundle_dir, "README.txt"), "w") do io
        println(io, "TestParticleGUI (Standalone Bundle)")
        println(io, "===================================")
        println(io)
        println(io, "Launch:")
        if Sys.iswindows()
            println(io, "  Extract the entire archive, then double-click TestParticleGUI.exe.")
            println(io, "  CLI flags are also supported directly via bin\\$(exe_name).exe.")
        elseif Sys.isapple()
            println(io, "  Drag TestParticleGUI.app to Applications and open it.")
            println(io, "  CLI flags: /Applications/TestParticleGUI.app/Contents/MacOS/$(exe_name)")
        else
            println(io, "  ./TestParticleGUI")
            println(io, "  ./TestParticleGUI --install-desktop   (register desktop menu entry & icon)")
        end
        println(io)
        println(io, "Optional flags:")
        println(io, "  --cpu             Use CPU software rasterizer (fallback if OpenGL 3.3 is unavailable)")
        println(io, "  --light           Start in light theme")
        println(io, "  --theme=NAME      dark, light, starship, high-contrast")
        println(io, "  --density=NAME    UI density: compact, standard, comfortable")
        println(io, "  --scenario=1..4   Select initial preset scenario")
        println(io, "  --mcp             Start with local MCP Agent Bridge enabled (127.0.0.1:47321)")
        println(io, "  --mcp-port=N      Start local MCP Agent Bridge on port N (0 = ephemeral)")
        println(io, "  --mcp-stdio       Run auto-discovering MCP stdio bridge for AI agents")
        println(io)
        println(io, "AI Agent (MCP):")
        println(io, "  Click 'Agent: Off' in the top-right header bar and toggle 'Enable Local Agent")
        println(io, "  Bridge (MCP)' on, then click 'Copy Gemini CLI Cmd' or 'Copy Antigravity JSON'.")
        println(io, "  Alternatively, point any stdio MCP client at the CLI binary with --mcp-stdio.")
        println(io)
        println(io, "Platform notes:")
        println(io, "  - macOS: if Gatekeeper blocks an unsigned build, run `xattr -cr /Applications/TestParticleGUI.app`.")
        println(io, "  - Windows: if SmartScreen prompts on first launch, choose More info -> Run anyway.")
        println(
            io,
            "  - Linux: requires system SDL2 (e.g. `sudo apt install libsdl2-2.0-0`).",
        )
    end
    return nothing
end

function _isolated_path()::String
    sep = Sys.iswindows() ? ";" : ":"
    julia_bin = normpath(Sys.BINDIR)
    parts = String[]
    for entry in split(get(ENV, "PATH", ""), sep)
        isempty(entry) && continue
        normpath(entry) == julia_bin && continue
        push!(parts, String(entry))
    end
    return join(parts, sep)
end

function _smoke_test_executable(exe_path::String, iso_path::String, tag::String)
    isfile(exe_path) || error("Missing bundled executable ($tag): $exe_path")
    mktempdir() do tmp
        screenshot_path = joinpath(tmp, "smoke.png")
        cmd_headless = addenv(
            `$exe_path --cpu --headless --frames=5`,
            "PATH" => iso_path,
            "JULIA_LOAD_PATH" => nothing,
            "JULIA_PROJECT" => nothing,
            "STRATA_LIBFREETYPE" => nothing,
        )
        run(cmd_headless)

        cmd_shot = addenv(
            `$exe_path --cpu --screenshot=$screenshot_path`,
            "PATH" => iso_path,
            "JULIA_LOAD_PATH" => nothing,
            "JULIA_PROJECT" => nothing,
            "STRATA_LIBFREETYPE" => nothing,
        )
        run(cmd_shot)

        isfile(screenshot_path) || error("Smoke screenshot was not created ($tag): $screenshot_path")
        sz = filesize(screenshot_path)
        sz > 1000 || error("Smoke screenshot unexpectedly small ($tag: $sz bytes)")
        hdr = open(io -> read(io, 4), screenshot_path)
        hdr == UInt8[0x89, 0x50, 0x4e, 0x47] || error("Smoke screenshot does not have a valid PNG header ($tag)")
        println("Smoke tests passed [$tag] (headless + screenshot $(sz) bytes).")
    end
    return nothing
end

function _run_smoke_tests(bundle_dir::String, exe_name::String)
    iso_path = _isolated_path()
    if Sys.isapple()
        exe_path = joinpath(bundle_dir, "$(APP_DISPLAY_NAME).app", "Contents", "MacOS", exe_name)
        _smoke_test_executable(exe_path, iso_path, "app-bundle")
    elseif Sys.iswindows()
        bin_exe = joinpath(bundle_dir, "bin", "$(exe_name).exe")
        top_exe = joinpath(bundle_dir, "$(APP_DISPLAY_NAME).exe")
        _smoke_test_executable(bin_exe, iso_path, "bin")
        _smoke_test_executable(top_exe, iso_path, "launcher")
        for p in (top_exe, bin_exe)
            ps_check = "Add-Type -AssemblyName System.Drawing; if (\$null -eq [System.Drawing.Icon]::ExtractAssociatedIcon('$p')) { exit 1 }"
            run(`powershell -NoProfile -Command $ps_check`)
        end
    else
        bin_exe = joinpath(bundle_dir, "bin", exe_name)
        top_exe = joinpath(bundle_dir, APP_DISPLAY_NAME)
        isfile(joinpath(bundle_dir, "assets", "icon.png")) || error("Missing bundled Linux icon")
        _smoke_test_executable(bin_exe, iso_path, "bin")
        _smoke_test_executable(top_exe, iso_path, "launcher")
        mktempdir() do xdg
            desktop_file = joinpath(xdg, "applications", "$(exe_name).desktop")
            icon_dest = joinpath(xdg, "icons", "hicolor", "512x512", "apps", "$(exe_name).png")
            run(addenv(`$top_exe --install-desktop`, "XDG_DATA_HOME" => xdg))
            (isfile(desktop_file) && isfile(icon_dest)) ||
                error("Desktop entry install failed under $xdg")
            run(addenv(`$top_exe --uninstall-desktop`, "XDG_DATA_HOME" => xdg))
            (!isfile(desktop_file) && !isfile(icon_dest)) ||
                error("Desktop entry uninstall failed under $xdg")
        end
    end
    return nothing
end

function _create_archive(output_dir::String, bundle_name::String)::String
    bundle_dir = joinpath(output_dir, bundle_name)
    if Sys.iswindows()
        archive_path = joinpath(output_dir, "$(bundle_name).zip")
        rm(archive_path; force = true)
        ps_cmd = "Compress-Archive -Path '$bundle_dir' -DestinationPath '$archive_path' -Force"
        run(`powershell -NoProfile -Command $ps_cmd`)
        return archive_path
    elseif Sys.isapple()
        archive_path = joinpath(output_dir, "$(bundle_name).dmg")
        rm(archive_path; force = true)
        mktempdir() do dmg_stage
            run(`cp -a $(joinpath(bundle_dir, "$(APP_DISPLAY_NAME).app")) $(joinpath(dmg_stage, "$(APP_DISPLAY_NAME).app"))`)
            symlink("/Applications", joinpath(dmg_stage, "Applications"))
            for fn in ("README.txt", "LICENSE")
                src = joinpath(bundle_dir, fn)
                isfile(src) && cp(src, joinpath(dmg_stage, fn); force = true)
            end
            last_err = nothing
            for attempt in 1:3
                try
                    rm(archive_path; force = true)
                    run(`hdiutil create -volname $APP_DISPLAY_NAME -srcfolder $dmg_stage -ov -format UDZO $archive_path`)
                    last_err = nothing
                    break
                catch e
                    last_err = e
                    attempt < 3 && sleep(2)
                end
            end
            last_err === nothing || throw(last_err)
        end
        return archive_path
    else
        archive_path = joinpath(output_dir, "$(bundle_name).tar.gz")
        rm(archive_path; force = true)
        run(`tar -czf $archive_path -C $output_dir $bundle_name`)
        return archive_path
    end
end

function _bundle_runtime_only!(
        recipe::BundleRecipe;
        exe_subdir::Union{Nothing, String} = nothing,
    )
    bundle_dir = recipe.output_dir::String
    mkpath(bundle_dir)
    image_recipe = recipe.link_recipe.image_recipe
    quiet = image_recipe.quiet
    pc = JuliaC.PackageCompiler

    ctx2 = pc.create_pkg_context(image_recipe.instantiated_project)
    stdlibs = unique(
        vcat(
            pc.gather_stdlibs_project(ctx2),
            intersect(pc._STDLIBS, map(x -> x.name, Base._sysimage_modules)),
        )
    )
    libs_info = JuliaC._JULIA_DECLARES_RUNTIME_LIBRARIES ?
        JuliaC.bundle_libraries(recipe, stdlibs) :
        pc.bundle_julia_libraries(bundle_dir, stdlibs; quiet)
    pc.bundle_cert(bundle_dir)

    libdir = recipe.libdir
    src_julia_dir = joinpath(bundle_dir, "julia")
    dirs_to_remove = String[]
    if isdir(src_julia_dir)
        dest_root = joinpath(bundle_dir, libdir)
        mkpath(dest_root)
        dest_julia_dir = joinpath(dest_root, "julia")
        if abspath(src_julia_dir) != abspath(dest_julia_dir)
            isdir(dest_julia_dir) && push!(dirs_to_remove, dest_julia_dir)
            mv(src_julia_dir, dest_julia_dir; force = true)
        end
        if Sys.iswindows()
            for (root, _, files) in walkdir(dest_julia_dir)
                for f in files
                    if endswith(f, ".dll")
                        cp(joinpath(root, f), joinpath(dest_root, f); force = true)
                    end
                end
            end
        end
    end

    outname = recipe.link_recipe.outname
    is_exe = image_recipe.output_type == "--output-exe"
    bindir = exe_subdir !== nothing ? exe_subdir : (Sys.iswindows() ? libdir : "bin")
    dest_dir = is_exe ? joinpath(bundle_dir, bindir) : joinpath(bundle_dir, libdir)
    mkpath(dest_dir)
    dest = joinpath(dest_dir, basename(outname))
    if abspath(outname) != abspath(dest)
        mv(outname, dest; force = true)
        recipe.link_recipe.outname = dest
    end

    JuliaC.remove_unnecessary_libraries(recipe)
    if JuliaC.is_privatize_enabled(recipe)
        JuliaC.privatize_libjulia!(recipe)
    end
    if Sys.isapple()
        JuliaC._codesign_bundle!(recipe)
    end
    for dir in dirs_to_remove
        rm(dir; force = true, recursive = true)
    end

    quiet || pc.print_bundle_info(libs_info, pc.BundledArtifacts(pc.BundledArtifactGroup[]))
    return nothing
end

function main(args::Vector{String})
    opts = _parse_args(args)
    bundle_name = "$(opts.exe_name)-$(_platform_tag())"
    bundle_dir = joinpath(opts.output_dir, bundle_name)
    rm(bundle_dir; recursive = true, force = true)
    mkpath(opts.output_dir)

    app_dir = Sys.isapple() ? joinpath(bundle_dir, "$(APP_DISPLAY_NAME).app") : ""
    bundle_root = Sys.isapple() ? joinpath(app_dir, "Contents") : bundle_dir
    exe_subdir = Sys.isapple() ? "MacOS" : nothing

    tmp_app = mktempdir()
    tmp_link = mktempdir()
    tmp_icon = Sys.iswindows() ? mktempdir() : ""
    win_icon_res = ""
    try
        _stage_app_copy!(tmp_app)
        if Sys.iswindows()
            win_icon_res = _compile_windows_icon_resource(tmp_icon)
        end

        img = ImageRecipe(;
            output_type = "--output-exe",
            file = tmp_app,
            trim_mode = "safe",
            add_ccallables = false,
            verbose = true,
            cpu_target = opts.cpu_target,
        )
        link = LinkRecipe(;
            image_recipe = img,
            outname = joinpath(tmp_link, opts.exe_name),
            rpath = "@bundle",
            ld_flags = Sys.iswindows() ? [win_icon_res] : String[],
        )
        bun = BundleRecipe(;
            link_recipe = link,
            output_dir = bundle_root,
        )

        compile_products(img)
        link_products(link)
        _bundle_runtime_only!(bun; exe_subdir = exe_subdir)
        if Sys.iswindows()
            _build_windows_launcher!(bundle_dir, opts.exe_name, win_icon_res)
        end
    finally
        rm(tmp_app; recursive = true, force = true)
        rm(tmp_link; recursive = true, force = true)
        isempty(tmp_icon) || rm(tmp_icon; recursive = true, force = true)
    end

    assets = _probe_strata_assets()
    _bake_strata_atlas!(bundle_root, assets.strata_dir)
    if Sys.iswindows()
        _stage_windows_jll_dlls!(bundle_root, assets.sdl_path, assets.lib_dirs)
    elseif Sys.isapple()
        _stage_macos_dylibs!(bundle_root, assets.sdl_path, assets.lib_dirs)
    else
        _stage_linux_icon!(bundle_dir)
        _write_linux_launcher!(bundle_dir, opts.exe_name)
    end

    _write_bundle_readme!(bundle_dir, opts.exe_name)
    license_src = joinpath(GUI_ROOT, "LICENSE")
    isfile(license_src) && cp(license_src, joinpath(bundle_dir, "LICENSE"); force = true)

    if Sys.isapple()
        resources_dir = joinpath(bundle_root, "Resources")
        mkpath(resources_dir)
        cp(joinpath(bundle_dir, "README.txt"), joinpath(resources_dir, "README.txt"); force = true)
        isfile(license_src) && cp(license_src, joinpath(resources_dir, "LICENSE"); force = true)
        _build_macos_icns!(resources_dir)
        _write_macos_info_plist!(bundle_root, opts.exe_name, _package_version())
        exe_path = joinpath(bundle_root, "MacOS", opts.exe_name)
        _sign_and_verify_macos_app!(app_dir, exe_path, bundle_root)
    end

    if !opts.skip_smoke
        _run_smoke_tests(bundle_dir, opts.exe_name)
    end

    if opts.archive
        archive_path = _create_archive(opts.output_dir, bundle_name)
        sz_mb = round(filesize(archive_path) / (1024 * 1024); digits = 2)
        println("Created archive: $archive_path ($(sz_mb) MiB)")
    else
        println("Created bundle: $bundle_dir")
    end
    return nothing
end

main(ARGS)
