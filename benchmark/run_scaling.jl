# Parallel scaling benchmark workflow for TestParticle.
#
# One entry point covers CPU strong/weak scaling, multi-node scaling, multi-GPU scaling,
# and the single-node throughput ladder:
#
#   threads         one node, `EnsembleThreads`, strong scaling over thread counts
#   threads-weak    one node, `EnsembleThreads`, weak scaling (particles per core fixed)
#   distributed     one node, `EnsembleDistributed`, strong scaling over worker counts
#   multinode       one worker per node, strong scaling through the SLURM queue
#   multinode-weak  one worker per node, weak scaling through the SLURM queue
#   multigpu        one node, 1 worker per GPU, strong scaling (`EnsembleKernel`, raw)
#   multigpu-weak   one node, 1 worker per GPU, weak scaling (`EnsembleKernel`, raw)
#   ladder          single-node comparison points (`Threads` large-N, `KernelCPU`, 1-GPU)
#   collect         merge per-job `multinode_*.csv` and `multinode_weak_*.csv`
#
# Every point is measured by the same `point` subcommand in a fresh process, so all modes
# share one CSV schema (see ScalingCommon.jl). Measurement never plots; render figures
# afterwards with plot_scaling.jl.
#
# Usage:
#   julia --project=benchmark benchmark/run_scaling.jl threads [counts...]
#   julia --project=benchmark benchmark/run_scaling.jl threads-weak [counts...]
#   julia --project=benchmark benchmark/run_scaling.jl distributed [counts...]
#   julia --project=benchmark benchmark/run_scaling.jl multinode [counts...]
#   julia --project=benchmark benchmark/run_scaling.jl multinode-weak [counts...]
#   julia --project=benchmark benchmark/run_scaling.jl multigpu [counts...]
#   julia --project=benchmark benchmark/run_scaling.jl multigpu-weak [counts...]
#   julia --project=benchmark -t auto benchmark/run_scaling.jl ladder
#   julia --project=benchmark benchmark/run_scaling.jl collect
#   julia -t 8 --project=benchmark benchmark/run_scaling.jl point threads 8 out.csv
#
# Every CPU mode is submittable through submit_slurm.sh, and GPU modes through
# submit_slurm_gpu.sh:
#   sbatch submit_slurm.sh threads
#   sbatch submit_slurm.sh threads-weak
#   sbatch submit_slurm.sh distributed 1 2 4 8 16 32 64 128
#   sbatch --nodes=4 submit_slurm.sh multinode
#   sbatch --nodes=4 submit_slurm.sh multinode-weak
#   sbatch submit_slurm_gpu.sh all
#
# Counts default to 1, 2, 4, 8 for `multinode`/`multinode-weak`, powers of two up to the
# physical core count for CPU local sweeps, and powers of two up to available GPUs for
# multi-GPU sweeps. Problem sizes come from environment variables:
#   TP_N_PARTICLES              default 16384 (CPU strong & ladder baseline)
#   TP_N_STEPS                  default 250000
#   TP_N_SAMPLES                default 3
#   TP_WEAK_PARTICLES_PER_CORE  default 128 (`threads-weak`)
#   TP_WEAK_PARTICLES_PER_NODE  default 65536 (`multinode-weak`)
#   TP_GPU_PARTICLES            default 2^22 = 4194304 (`multigpu`)
#   TP_WEAK_PARTICLES_PER_GPU   default 2^21 = 2097152 (`multigpu-weak`)
#   TP_LADDER_LARGE_N           default 65536 (`ladder` large-N threads point)
#   TP_GPU_BACKEND              default CUDA (`multigpu`, `multigpu-weak`, `ladder`)
#   TP_GPU_SAVEAT               default saveat; set to `none` for final-state-only
#   TP_GPU_PIN                  optional true/false override for host staging pinning
#   TP_BENCH_OUT_DIR            optional output directory for CSVs (default: benchmark/)

using Distributed
using Printf
using Statistics: median
using TestParticle
using BorisPushers
import KernelAbstractions as KA

include(joinpath(@__DIR__, "ScalingCommon.jl"))
using .ScalingCommon

# `SlurmManager` is only needed inside an allocation. Load it here rather than lazily
# inside the measurement, because a binding introduced by `using` in a running function
# lands in a newer world than the call that wants it, which fails with UndefVarError.
if haskey(ENV, "SLURM_JOB_ID")
    @eval using SlurmClusterManager
end

const BENCH_DIR = @__DIR__
const SCRIPT_PATH = @__FILE__
const DEFAULT_NODES = [1, 2, 4, 8]
const POLL_INTERVAL = 15
const ACTIVE_STATES = Set(
    [
        "PENDING", "RUNNING", "CONFIGURING", "SUSPENDED", "COMPLETING", "REQUEUE",
        "RESIZING",
    ]
)

function env_int(name, default)
    v = strip(get(ENV, name, ""))
    return isempty(v) ? default : parse(Int, v)
end

const WEAK_PARTICLES_PER_CORE = env_int("TP_WEAK_PARTICLES_PER_CORE", 128)
const WEAK_PARTICLES_PER_NODE = env_int("TP_WEAK_PARTICLES_PER_NODE", 65_536)
const GPU_PARTICLES = env_int("TP_GPU_PARTICLES", 1 << 22)
const WEAK_PARTICLES_PER_GPU = env_int("TP_WEAK_PARTICLES_PER_GPU", 1 << 21)
const LADDER_LARGE_N = env_int("TP_LADDER_LARGE_N", 65_536)

function output_dir()
    override = strip(get(ENV, "TP_BENCH_OUT_DIR", ""))
    dir = isempty(override) ? BENCH_DIR : abspath(override)
    mkpath(dir)
    return dir
end

function gpu_saveat_option()
    opt = lowercase(strip(get(ENV, "TP_GPU_SAVEAT", "saveat")))
    opt in ("none", "false", "0", "final") && return ()
    return SAVEAT
end

function gpu_pin_option()
    opt = lowercase(strip(get(ENV, "TP_GPU_PIN", "")))
    isempty(opt) && return nothing
    opt in ("true", "1", "yes") && return true
    opt in ("false", "0", "no") && return false
    error("Invalid TP_GPU_PIN='$opt'; expected true, false, or unset.")
end

function gpu_backend_symbol(default::AbstractString = "CUDA")
    raw = strip(get(ENV, "TP_GPU_BACKEND", default))
    isempty(raw) && return nothing
    b = uppercase(raw)
    b in ("NONE", "CPU") && return nothing
    b == "CUDA" && return :CUDA
    b == "AMDGPU" && return :AMDGPU
    b == "METAL" && return :Metal
    b in ("ONEAPI", "ONE_API") && return :oneAPI
    error("Unknown TP_GPU_BACKEND='$raw'; choose CUDA, AMDGPU, Metal, oneAPI, or NONE.")
end

function make_ka_backend(pkg_sym::Symbol)
    mod = getfield(Main, pkg_sym)
    pkg_sym === :CUDA && return mod.CUDABackend()
    pkg_sym === :AMDGPU && return mod.ROCBackend()
    pkg_sym === :Metal && return mod.MetalBackend()
    pkg_sym === :oneAPI && return mod.oneAPIBackend()
    error("Unsupported GPU package: $pkg_sym")
end

"""
    physical_cpu_count(path = "/proc/cpuinfo") -> Int

Physical cores on this host, the sensible upper bound for a threaded sweep.
`Sys.CPU_THREADS` counts logical CPUs, so on a node with simultaneous multithreading it is
twice the core count and the extra points only measure hyperthreading. The count comes from
the `physical id` and `core id` fields of `/proc/cpuinfo`, falling back to the logical
count when the file or those fields are unavailable.
"""
function physical_cpu_count(path::AbstractString = "/proc/cpuinfo")
    isfile(path) || return Sys.CPU_THREADS
    cores = Set{Tuple{String, String}}()
    block = Dict{String, String}()
    for line in eachline(path)
        if isempty(strip(line))
            record_core!(cores, block)
            empty!(block)
            continue
        end
        parts = split(line, ':', limit = 2)
        length(parts) == 2 && (block[strip(parts[1])] = strip(parts[2]))
    end
    record_core!(cores, block)
    return isempty(cores) ? Sys.CPU_THREADS : length(cores)
end

function record_core!(cores, block)
    socket = get(block, "physical id", nothing)
    core = get(block, "core id", nothing)
    if socket !== nothing && core !== nothing
        push!(cores, (socket, core))
    end
    return nothing
end

"""
    max_threads() -> Int

Upper bound for the thread and worker sweeps: `TP_MAX_THREADS` when set, otherwise the
physical core count.
"""
function max_threads()
    override = strip(get(ENV, "TP_MAX_THREADS", ""))
    return isempty(override) ? physical_cpu_count() : parse(Int, override)
end

"""
    default_local_counts() -> Vector{Int}

Powers of two up to `max_threads()`, with that bound appended when it is not itself a power
of two.
"""
function default_local_counts()
    max_count = max(1, max_threads())
    counts = [2^i for i in 0:floor(Int, log2(max_count))]
    max_count in counts || push!(counts, max_count)
    return counts
end

function default_gpu_counts()
    override = strip(get(ENV, "TP_MAX_GPUS", ""))
    max_gpus = if !isempty(override)
        parse(Int, override)
    elseif haskey(ENV, "SLURM_GPUS_ON_NODE")
        m = match(r"\d+", ENV["SLURM_GPUS_ON_NODE"])
        m === nothing ? 4 : parse(Int, m.match)
    else
        4
    end
    max_gpus = max(1, max_gpus)
    counts = [2^i for i in 0:floor(Int, log2(max_gpus))]
    max_gpus in counts || push!(counts, max_gpus)
    return counts
end

function print_points(points)
    isempty(points) && return nothing
    speedup = speedups(points)
    println()
    @printf(
        "%-14s | %-15s | %-7s | %-9s | %-10s | %-12s | %-8s\n",
        "Mode", "Ensemble", "Count", "Particles", "Time (s)", "Msteps/s", "Speedup"
    )
    println("-"^92)
    for (p, s) in zip(points, speedup)
        @printf(
            "%-14s | %-15s | %-7d | %-9d | %10.3f | %12.2f | %7.2fx\n",
            p.mode, p.ensemble_alg, p.count, p.particles, p.median_s, throughput(p), s
        )
    end
    return nothing
end

"""
    print_environment()

Log the Julia version and the TestParticle/BorisPushers/KernelAbstractions builds being
measured, so a job log always records which packages the numbers belong to.
"""
function print_environment()
    progress("Julia $(VERSION), project $(something(Base.active_project(), "none"))")
    progress("TestParticle v$(pkgversion(TestParticle)) at $(pathof(TestParticle))")
    progress("BorisPushers v$(pkgversion(BorisPushers)) at $(pathof(BorisPushers))")
    progress("KernelAbstractions v$(pkgversion(KA))")
    return nothing
end

"""
    setup_workers(pids)

Load ScalingCommon.jl on every worker. `TestParticle` serializes `prob_func` and the
field functions by name, so the module they are defined in has to exist on each process
that receives the problem.
"""
function setup_workers(pids)
    path = joinpath(BENCH_DIR, "ScalingCommon.jl")
    @everywhere pids include($path)
    return nothing
end

function point_threads(count; weak::Bool = false)
    actual = Threads.nthreads()
    actual == count || @warn "Julia started with $actual threads" requested = count
    n_particles = weak ? actual * WEAK_PARTICLES_PER_CORE : N_PARTICLES
    mode_name = weak ? "threads-weak" : "threads"
    timing = measure(EnsembleThreads(), make_problem(); n_particles)
    return [
        ScalingPoint(
            mode_name, "threads", actual, 1, actual, "Threads", n_particles, N_STEPS,
            timing.median, timing.min, timing.max,
        ),
    ]
end

function point_distributed(count)
    pids = addprocs(count; exeflags = ["--project=$(Base.active_project())"])
    try
        setup_workers(pids)
        timing = measure(EnsembleDistributed(), make_problem(); n_particles = N_PARTICLES)
        return [
            ScalingPoint(
                "distributed", "workers", nworkers(), nworkers(), 1, "Distributed",
                N_PARTICLES, N_STEPS, timing.median, timing.min, timing.max,
            ),
        ]
    finally
        rmprocs(pids)
    end
end

"""
    ensemble_alg(name)

Resolve an ensemble algorithm by name, for the configurable multinode list.
"""
function ensemble_alg(name)
    name == "SplitThreads" && return EnsembleSplitThreads()
    name == "Distributed" && return EnsembleDistributed()
    return error("Unknown ensemble algorithm `$name`; choose SplitThreads or Distributed")
end

"""
    multinode_algs(; weak = false) -> Vector{String}

Ensemble algorithms timed in a multinode measurement, from `TP_MULTINODE_ALGS`, a
comma-separated list. Strong scaling defaults to `SplitThreads,Distributed`; weak scaling
defaults to `SplitThreads` alone.
"""
function multinode_algs(; weak::Bool = false)
    override = strip(get(ENV, "TP_MULTINODE_ALGS", ""))
    isempty(override) && return weak ? ["SplitThreads"] : ["SplitThreads", "Distributed"]
    return strip.(split(override, ','))
end

function point_multinode(count; weak::Bool = false)
    haskey(ENV, "SLURM_JOB_NUM_NODES") ||
        error("multinode measurement must run inside a SLURM allocation")
    n_nodes = parse(Int, ENV["SLURM_JOB_NUM_NODES"])
    n_nodes == count || @warn "Allocation has $n_nodes node(s)" requested = count
    n_particles = weak ? n_nodes * WEAK_PARTICLES_PER_NODE : N_PARTICLES
    mode_name = weak ? "multinode-weak" : "multinode"

    cpus_per_task = get(ENV, "SLURM_CPUS_PER_TASK", "1")
    pids = addprocs(
        SlurmManager();
        exeflags = ["--threads=$cpus_per_task", "--project=$(Base.active_project())"]
    )
    try
        setup_workers(pids)
        threads_per_worker = maximum(fetch(@spawnat w Threads.nthreads()) for w in pids)
        prob = make_problem()
        results = [
            (name, measure(ensemble_alg(name), prob; n_particles))
                for name in multinode_algs(; weak)
        ]
        return [
            ScalingPoint(
                mode_name, "nodes", n_nodes, length(pids), threads_per_worker,
                name, n_particles, N_STEPS, t.median, t.min, t.max,
            ) for (name, t) in results
        ]
    finally
        rmprocs(pids)
    end
end

function _chunk_ranges(n_total::Int, n_chunks::Int)
    return [
        ((i - 1) * n_total ÷ n_chunks + 1):(i * n_total ÷ n_chunks)
            for i in 1:n_chunks
    ]
end

function point_multigpu(count; weak::Bool = false)
    gpu_pkg = gpu_backend_symbol("CUDA")
    gpu_pkg === nothing &&
        error("multigpu requires a GPU backend (set TP_GPU_BACKEND=CUDA)")
    n_particles = weak ? count * WEAK_PARTICLES_PER_GPU : GPU_PARTICLES
    mode_name = weak ? "multigpu-weak" : "multigpu"
    saveat = gpu_saveat_option()
    pin = gpu_pin_option()
    save_start = false

    pids = addprocs(count; exeflags = ["--project=$(Base.active_project())"])
    try
        setup_workers(pids)
        worker_setup = quote
            using TestParticle
            using BorisPushers
            import KernelAbstractions as KA
            const _GPU_WORKER_STATE = Ref{NamedTuple}()
        end
        using_expr = Expr(:using, Expr(:., gpu_pkg))
        fetch.([@spawnat pid Core.eval(Main, worker_setup) for pid in pids])
        fetch.([@spawnat pid Core.eval(Main, using_expr) for pid in pids])

        ranges = _chunk_ranges(n_particles, count)
        n_warm = min(N_WARMUP, minimum(length, ranges))

        # Bind each worker to its own GPU and pre-allocate chunk initial states untimed.
        init_futures = map(enumerate(pids)) do (i, pid)
            r = ranges[i]
            @spawnat pid begin
                mod = getfield(Main, gpu_pkg)
                if gpu_pkg === :CUDA
                    devs = collect(mod.devices())
                    length(devs) >= count || error(
                        "Requested $count GPUs, but only $(length(devs)) visible."
                    )
                    mod.device!(devs[i])
                    backend = mod.CUDABackend()
                    dev_name = string(mod.name(mod.device()))
                elseif gpu_pkg === :AMDGPU
                    devs = mod.devices()
                    length(devs) >= count || error(
                        "Requested $count GPUs, but only $(length(devs)) visible."
                    )
                    mod.device!(devs[i])
                    backend = mod.ROCBackend()
                    dev_name = string(mod.device())
                else
                    error("Multi-GPU device selection is implemented for CUDA and AMDGPU.")
                end
                prob = Main.ScalingCommon.make_problem()
                u0_warm = Main.ScalingCommon.make_initial_states(n_warm; offset = 0)
                u0_full = Main.ScalingCommon.make_initial_states(
                    length(r); offset = first(r) - 1
                )
                Main._GPU_WORKER_STATE[] = (; backend, prob, u0_warm, u0_full)
                dev_name
            end
        end
        dev_names = fetch.(init_futures)
        progress("  GPUs ($(gpu_pkg)): $(join(dev_names, ", "))")

        run_all(use_warm::Bool) = begin
            futs = [
                @spawnat pid begin
                    st = Main._GPU_WORKER_STATE[]
                    u0 = use_warm ? st.u0_warm : st.u0_full
                    res = solve(
                        st.prob, Boris(), st.backend;
                        trajectories = size(u0, 1), dt = Main.ScalingCommon.DT,
                        saveat, save_everystep = false,
                        u0, raw_output = true, save_start, pin
                    )
                    KA.synchronize(st.backend)
                    size(res.u)
                end for pid in pids
            ]
            return fetch.(futs)
        end

        reclaim_all() = begin
            futs = [
                @spawnat pid Main.ScalingCommon.reclaim_device!(
                    Main._GPU_WORKER_STATE[].backend
                )
                    for pid in pids
            ]
            fetch.(futs)
            return nothing
        end

        progress(@sprintf("  warmup: %d trajectories/GPU (compile)", n_warm))
        run_all(true)
        reclaim_all()

        warmup_s = @elapsed run_all(false)
        progress(
            @sprintf(
                "  warmup: %d trajectories total, %.3f s, discarded", n_particles, warmup_s
            )
        )

        samples = Vector{Float64}(undef, N_SAMPLES)
        for i in eachindex(samples)
            reclaim_all()
            samples[i] = @elapsed run_all(false)
            progress(
                @sprintf(
                    "  sample %d/%d: %.3f s (%.2f M particle-steps/s)",
                    i, N_SAMPLES, samples[i], throughput(samples[i], n_particles)
                )
            )
        end
        reclaim_all()
        t_med = median(samples)
        progress(
            @sprintf(
                "  median: %.3f s (range %.3f to %.3f)",
                t_med, minimum(samples), maximum(samples)
            )
        )
        return [
            ScalingPoint(
                mode_name, "gpus", count, count, 1, "Kernel$(gpu_pkg)Raw",
                n_particles, N_STEPS, t_med, minimum(samples), maximum(samples),
            ),
        ]
    finally
        rmprocs(pids)
    end
end

function point_ladder()
    nthreads = Threads.nthreads()
    prob = make_problem()
    points = ScalingPoint[]

    progress("  [ladder] EnsembleThreads, $nthreads threads, $LADDER_LARGE_N particles")
    t_thr = measure(EnsembleThreads(), prob; n_particles = LADDER_LARGE_N)
    push!(
        points,
        ScalingPoint(
            "ladder", "threads", nthreads, 1, nthreads, "Threads",
            LADDER_LARGE_N, N_STEPS, t_thr.median, t_thr.min, t_thr.max,
        ),
    )

    progress(
        "  [ladder] EnsembleKernel(CPU), $nthreads threads, $N_PARTICLES particles (raw)"
    )
    t_ka = measure_kernel(KA.CPU(), prob; n_particles = N_PARTICLES, raw = true)
    push!(
        points,
        ScalingPoint(
            "ladder", "threads", nthreads, 1, nthreads, "KernelCPURaw",
            N_PARTICLES, N_STEPS, t_ka.median, t_ka.min, t_ka.max,
        ),
    )

    gpu_pkg = gpu_backend_symbol("")
    if gpu_pkg !== nothing
        loaded = try
            @eval Main using $gpu_pkg
            true
        catch err
            @warn "Skipping GPU ladder points: could not load $gpu_pkg" exception = err
            false
        end
        if loaded
            backend = Base.invokelatest(make_ka_backend, gpu_pkg)
            saveat = gpu_saveat_option()
            pin = gpu_pin_option()

            progress("  [ladder] 1 GPU ($gpu_pkg) ODESolution, $N_PARTICLES particles")
            t_gpu = Base.invokelatest(
                measure_kernel, backend, prob;
                n_particles = N_PARTICLES, raw = false, saveat, pin
            )
            push!(
                points,
                ScalingPoint(
                    "ladder", "gpus", 1, 1, 1, "Kernel$(gpu_pkg)",
                    N_PARTICLES, N_STEPS, t_gpu.median, t_gpu.min, t_gpu.max,
                ),
            )

            progress("  [ladder] 1 GPU ($gpu_pkg) raw output, $N_PARTICLES particles")
            t_gpu_raw = Base.invokelatest(
                measure_kernel, backend, prob;
                n_particles = N_PARTICLES, raw = true, saveat, save_start = false, pin
            )
            push!(
                points,
                ScalingPoint(
                    "ladder", "gpus", 1, 1, 1, "Kernel$(gpu_pkg)Raw",
                    N_PARTICLES, N_STEPS, t_gpu_raw.median, t_gpu_raw.min, t_gpu_raw.max,
                ),
            )
        end
    end

    return points
end

function point_mode(mode, count, out_path)
    progress("$mode point: count=$count, steps=$N_STEPS, samples=$N_SAMPLES")
    points = if mode == "threads"
        point_threads(count; weak = false)
    elseif mode == "threads-weak"
        point_threads(count; weak = true)
    elseif mode == "distributed"
        point_distributed(count)
    elseif mode == "multinode"
        point_multinode(count; weak = false)
    elseif mode == "multinode-weak"
        point_multinode(count; weak = true)
    elseif mode == "multigpu"
        point_multigpu(count; weak = false)
    elseif mode == "multigpu-weak"
        point_multigpu(count; weak = true)
    elseif mode == "ladder"
        point_ladder()
    else
        error("Unknown measurement mode: $mode")
    end
    write_points(out_path, points)
    print_points(points)
    println("Wrote $(length(points)) row(s) to $out_path")
    return nothing
end

const LOCAL_OUTPUTS = Dict(
    "threads" => "threads_scaling.csv",
    "threads-weak" => "threads_weak_scaling.csv",
    "distributed" => "distributed_scaling.csv",
    "multigpu" => "multigpu_scaling.csv",
    "multigpu-weak" => "multigpu_weak_scaling.csv",
)

is_weak_mode(mode::AbstractString) = endswith(mode, "-weak")

function run_local_sweep(mode, counts)
    out_dir = output_dir()
    out_path = joinpath(out_dir, LOCAL_OUTPUTS[mode])
    weak = is_weak_mode(mode)
    progress("="^72)
    progress("$(uppercasefirst(mode)) sweep over counts $counts")
    progress(
        "Host: $(Sys.CPU_THREADS) logical CPUs, $(physical_cpu_count()) physical cores"
    )
    if mode == "threads-weak"
        progress(
            "$WEAK_PARTICLES_PER_CORE particles/core, $N_STEPS steps, " *
                "$N_SAMPLES sample(s) per point"
        )
    elseif mode == "multigpu"
        progress("$GPU_PARTICLES particles, $N_STEPS steps, $N_SAMPLES sample(s) per point")
    elseif mode == "multigpu-weak"
        progress(
            "$WEAK_PARTICLES_PER_GPU particles/GPU, $N_STEPS steps, " *
                "$N_SAMPLES sample(s) per point"
        )
    else
        progress("$N_PARTICLES particles, $N_STEPS steps, $N_SAMPLES sample(s) per point")
    end
    progress("Each point runs in its own process.")
    progress("Output: $out_path (re-measured counts replace stored rows)")
    progress("="^72)

    tmp = mktempdir(out_dir)
    points = ScalingPoint[]
    try
        for count in counts
            child_csv = joinpath(tmp, "$(mode)_$(count).csv")
            project = Base.active_project()
            julia = mode in ("threads", "threads-weak") ?
                `$(Base.julia_cmd()) -t $count` : Base.julia_cmd()
            cmd = `$julia --project=$project $SCRIPT_PATH point $mode $count $child_csv`
            progress("Measuring $(mode) point at count = $count")
            run(cmd)
            append!(points, read_points(child_csv))
        end
    finally
        rm(tmp; recursive = true, force = true)
    end
    stored = isfile(out_path) ? read_points(out_path) : ScalingPoint[]
    merged = merge_points(stored, points; same_workload = !weak)
    sort!(merged; by = p -> (p.count, p.ensemble_alg))
    write_points(out_path, merged)
    print_points(merged)
    println("\nSaved $(length(merged)) row(s) to $out_path")
    return out_path
end

function run_ladder()
    out_path = joinpath(output_dir(), "throughput_ladder.csv")
    points = point_ladder()
    stored = isfile(out_path) ? read_points(out_path) : ScalingPoint[]
    merged = merge_points(stored, points; same_workload = false)
    sort!(merged; by = p -> (p.ensemble_alg, p.particles, p.count))
    write_points(out_path, merged)
    print_points(merged)
    println("\nSaved $(length(merged)) row(s) to $out_path")
    return out_path
end

function multinode_prefix(weak::Bool)
    return weak ? "multinode_weak_" : "multinode_"
end

function multinode_output_name(weak::Bool)
    return weak ? "multinode_weak_scaling.csv" : "multinode_scaling.csv"
end

function clear_previous_results(; weak::Bool = false)
    dir = output_dir()
    prefix = multinode_prefix(weak)
    merged_name = multinode_output_name(weak)
    for f in readdir(dir)
        startswith(f, prefix) && endswith(f, ".csv") || continue
        f == merged_name && continue
        !weak && startswith(f, "multinode_weak_") && continue
        rm(joinpath(dir, f); force = true)
    end
    return nothing
end

function submit_job(nodes, extra_args; mode::AbstractString = "multinode")
    script = joinpath(BENCH_DIR, "submit_slurm.sh")
    location = "--export=ALL,TP_BENCH_DIR=$BENCH_DIR"
    out = try
        read(
            `sbatch --parsable --nodes=$nodes $extra_args $location $script $mode`,
            String,
        )
    catch err
        @warn "sbatch failed for $nodes node(s)" exception = err
        return nothing
    end
    m = match(r"\d+", out)
    if m === nothing
        @warn "Could not parse a job id from sbatch output" output = out
        return nothing
    end
    return m.match
end

function active_states(ids)
    out = try
        read(`squeue -j $(join(ids, ",")) -h -o %T`, String)
    catch
        return String[]
    end
    return strip.(split(strip(out), '\n'; keepempty = false))
end

function wait_for_jobs(ids)
    while any(in(ACTIVE_STATES), active_states(ids))
        sleep(POLL_INTERVAL)
    end
    return nothing
end

function collect_results(; weak::Bool = false)
    dir = output_dir()
    prefix = multinode_prefix(weak)
    merged_name = multinode_output_name(weak)
    points = ScalingPoint[]
    for f in sort(readdir(dir))
        startswith(f, prefix) && endswith(f, ".csv") || continue
        f == merged_name && continue
        !weak && startswith(f, "multinode_weak_") && continue
        append!(points, read_points(joinpath(dir, f)))
    end
    return points
end

"""
    collect_multinode(; weak = false, required = true) -> Union{String, Nothing}

Merge every per-job `multinode_<jobid>.csv` (or `multinode_weak_<jobid>.csv`) into the
combined scaling CSV and print the speedup table.
"""
function collect_multinode(; weak::Bool = false, required::Bool = true)
    points = collect_results(; weak)
    if isempty(points)
        required || return nothing
        prefix = multinode_prefix(weak)
        error(
            "No $(prefix)*.csv found; check res_scaling_*.txt and err_scaling_*.txt."
        )
    end
    sort!(points; by = p -> (p.count, p.ensemble_alg))
    seen = Set{Tuple{Int, String}}()
    for p in points
        key = (p.count, p.ensemble_alg)
        key in seen &&
            @warn "Duplicate point; remove the stale per-job CSV" point = key
        push!(seen, key)
    end
    out_path = joinpath(output_dir(), multinode_output_name(weak))
    write_points(out_path, points)
    print_points(points)
    println("\nSaved $out_path")
    return out_path
end

function run_multinode_sweep(node_counts; weak::Bool = false)
    mode = weak ? "multinode-weak" : "multinode"
    extra_args = split(get(ENV, "TP_SBATCH_ARGS", ""))
    clear_previous_results(; weak)

    ids = String[]
    for nodes in node_counts
        id = submit_job(nodes, extra_args; mode)
        id === nothing && continue
        push!(ids, id)
        println("Submitted $mode $nodes node(s) as job $id")
    end
    isempty(ids) && error("No jobs were submitted; see the warnings above.")

    wait_for_jobs(ids)
    collect_multinode(; weak)
    return nothing
end

function main(args = ARGS)
    print_environment()
    isempty(args) && error(
        "Usage: run_scaling.jl <threads|threads-weak|distributed|multinode|" *
            "multinode-weak|multigpu|multigpu-weak|ladder|collect> [counts...]"
    )
    mode, rest = args[1], args[2:end]

    if mode == "point"
        length(rest) == 3 || error("Usage: run_scaling.jl point <mode> <count> <outfile>")
        point_mode(rest[1], parse(Int, rest[2]), rest[3])
    elseif haskey(LOCAL_OUTPUTS, mode)
        counts = if !isempty(rest)
            parse.(Int, rest)
        elseif startswith(mode, "multigpu")
            default_gpu_counts()
        else
            default_local_counts()
        end
        run_local_sweep(mode, counts)
    elseif mode == "ladder"
        run_ladder()
    elseif mode == "collect"
        strong_out = collect_multinode(; weak = false, required = false)
        weak_out = collect_multinode(; weak = true, required = false)
        if strong_out === nothing && weak_out === nothing
            error(
                "No multinode_*.csv or multinode_weak_*.csv found; " *
                    "check res_scaling_*.txt and err_scaling_*.txt."
            )
        end
    elseif mode in ("multinode", "multinode-weak")
        weak = mode == "multinode-weak"
        if haskey(ENV, "SLURM_JOB_ID")
            default_nodes = isempty(rest) ? "1" : rest[1]
            n_nodes = parse(Int, get(ENV, "SLURM_JOB_NUM_NODES", default_nodes))
            prefix = multinode_prefix(weak)
            out = joinpath(output_dir(), "$(prefix)$(ENV["SLURM_JOB_ID"]).csv")
            point_mode(mode, n_nodes, out)
        else
            counts = isempty(rest) ? DEFAULT_NODES : parse.(Int, rest)
            run_multinode_sweep(counts; weak)
        end
    else
        error(
            "Unknown mode `$mode`; choose threads, threads-weak, distributed, " *
                "multinode, multinode-weak, multigpu, multigpu-weak, ladder, or collect."
        )
    end
    return nothing
end

if isempty(PROGRAM_FILE) || abspath(PROGRAM_FILE) == @__FILE__
    main()
end
