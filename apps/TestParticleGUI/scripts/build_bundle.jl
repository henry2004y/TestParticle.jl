using JuliaC

const GUI_ROOT = normpath(joinpath(@__DIR__, ".."))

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
    println("FT_PATH=", Strata.FreeType2_jll.libfreetype_path)
    println("SDL_PATH=", Strata.SDL2_jll.libsdl2_path)
    for d in vcat(Strata.FreeType2_jll.LIBPATH_list, Strata.SDL2_jll.LIBPATH_list)
        println("LIB_DIR=", d)
    end
    """
    cmd = addenv(
        `$(Base.julia_cmd()) --startup-file=no --project=$GUI_ROOT -e $probe_expr`,
        "JULIA_LOAD_PATH" => nothing,
    )
    out = read(cmd, String)

    strata_dir = ""
    ft_path = ""
    sdl_path = ""
    lib_dirs = String[]

    for raw in eachline(IOBuffer(out))
        line = strip(raw)
        if startswith(line, "STRATA_DIR=")
            strata_dir = String(line[12:end])
        elseif startswith(line, "FT_PATH=")
            ft_path = String(line[9:end])
        elseif startswith(line, "SDL_PATH=")
            sdl_path = String(line[10:end])
        elseif startswith(line, "LIB_DIR=")
            d = String(line[9:end])
            isempty(d) || (d in lib_dirs) || push!(lib_dirs, d)
        end
    end

    isdir(strata_dir) || error("Could not locate Strata package directory")
    return (; strata_dir, ft_path, sdl_path, lib_dirs)
end

function _stage_fonts!(bundle_dir::String, strata_dir::String)
    fonts_src = joinpath(strata_dir, "assets", "fonts")
    isdir(fonts_src) || return nothing
    fonts_dst = joinpath(bundle_dir, "assets", "fonts")
    mkpath(dirname(fonts_dst))
    cp(fonts_src, fonts_dst; force = true)
    return nothing
end

function _stage_windows_jll_dlls!(
        bundle_dir::String,
        ft_path::String,
        sdl_path::String,
        lib_dirs::Vector{String},
    )
    bin_dir = joinpath(bundle_dir, "bin")
    mkpath(bin_dir)
    julia_bin = normpath(Sys.BINDIR)

    for p in (sdl_path, ft_path)
        isfile(p) || error("Missing JLL DLL: $p")
        cp(p, joinpath(bin_dir, basename(p)); force = true)
    end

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
        ft_path::String,
        sdl_path::String,
        lib_dirs::Vector{String},
    )
    lib_dir = joinpath(bundle_dir, "lib")
    mkpath(lib_dir)

    seeds = Tuple{String, String}[
        ("libfreetype.6.dylib", ft_path),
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

function _write_bundle_readme!(bundle_dir::String, exe_name::String)
    exe_file = Sys.iswindows() ? "$(exe_name).exe" : exe_name
    open(joinpath(bundle_dir, "README.txt"), "w") do io
        println(io, "TestParticleGUI (Standalone Bundle)")
        println(io, "===================================")
        println(io)
        println(io, "Launch:")
        println(io, "  bin/$(exe_file)")
        println(io)
        println(io, "Optional flags:")
        println(io, "  --cpu             Use CPU software rasterizer (fallback if OpenGL 3.3 is unavailable)")
        println(io, "  --light           Start in light theme")
        println(io, "  --scenario=1..4   Select initial preset scenario")
        println(io)
        println(io, "Platform notes:")
        println(io, "  - Linux: requires system SDL2 and FreeType (e.g. `sudo apt install libsdl2-2.0-0 libfreetype6`).")
        println(io, "  - macOS: if Gatekeeper blocks an unsigned build, run `xattr -cr <bundle_dir>`.")
        println(io, "  - Windows: if SmartScreen prompts on first launch, choose More info -> Run anyway.")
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

function _run_smoke_tests(bundle_dir::String, exe_name::String)
    exe_file = Sys.iswindows() ? "$(exe_name).exe" : exe_name
    exe_path = joinpath(bundle_dir, "bin", exe_file)
    isfile(exe_path) || error("Missing bundled executable: $exe_path")

    iso_path = _isolated_path()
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

        isfile(screenshot_path) || error("Smoke screenshot was not created: $screenshot_path")
        sz = filesize(screenshot_path)
        sz > 1000 || error("Smoke screenshot unexpectedly small ($sz bytes)")
        hdr = open(io -> read(io, 4), screenshot_path)
        hdr == UInt8[0x89, 0x50, 0x4e, 0x47] || error("Smoke screenshot does not have a valid PNG header")
        println("Smoke tests passed (headless + screenshot $(sz) bytes).")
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
    else
        archive_path = joinpath(output_dir, "$(bundle_name).tar.gz")
        rm(archive_path; force = true)
        run(`tar -czf $archive_path -C $output_dir $bundle_name`)
        return archive_path
    end
end

function _bundle_runtime_only!(recipe::BundleRecipe)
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
    bindir = Sys.iswindows() ? libdir : "bin"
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

    tmp_app = mktempdir()
    tmp_link = mktempdir()
    try
        _stage_app_copy!(tmp_app)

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
        )
        bun = BundleRecipe(;
            link_recipe = link,
            output_dir = bundle_dir,
        )

        compile_products(img)
        link_products(link)
        _bundle_runtime_only!(bun)
    finally
        rm(tmp_app; recursive = true, force = true)
        rm(tmp_link; recursive = true, force = true)
    end

    assets = _probe_strata_assets()
    _stage_fonts!(bundle_dir, assets.strata_dir)
    if Sys.iswindows()
        _stage_windows_jll_dlls!(bundle_dir, assets.ft_path, assets.sdl_path, assets.lib_dirs)
    elseif Sys.isapple()
        _stage_macos_dylibs!(bundle_dir, assets.ft_path, assets.sdl_path, assets.lib_dirs)
    end
    _write_bundle_readme!(bundle_dir, opts.exe_name)
    license_src = joinpath(GUI_ROOT, "LICENSE")
    isfile(license_src) && cp(license_src, joinpath(bundle_dir, "LICENSE"); force = true)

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
