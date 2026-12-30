# Scaling plots
#
# Reads the CSV files produced by run_scaling.jl and renders the corresponding figures.
# All three benchmark modes share one CSV schema, so every figure is drawn from the same
# reader. Select figures by name, or use `all`:
#
#   julia --project=<env-with-CairoMakie> benchmark/plot_scaling.jl             # cpu
#   julia --project=<env-with-CairoMakie> benchmark/plot_scaling.jl threads
#   julia --project=<env-with-CairoMakie> benchmark/plot_scaling.jl distributed
#   julia --project=<env-with-CairoMakie> benchmark/plot_scaling.jl multinode
#   julia --project=<env-with-CairoMakie> benchmark/plot_scaling.jl gpu
#   julia --project=<env-with-CairoMakie> benchmark/plot_scaling.jl overview
#   julia --project=<env-with-CairoMakie> benchmark/plot_scaling.jl ladder
#   julia --project=<env-with-CairoMakie> benchmark/plot_scaling.jl paper
#   julia --project=<env-with-CairoMakie> benchmark/plot_scaling.jl all
#
# Options:
#   --out=<path>      output figure (single figure only)
#   --file=<csv>      input CSV, relative to the data directory (single figure only)
#   --dir=<path>      directory holding benchmark CSV/markdown files (default: benchmark/)
#   --machine=<name>  machine name shown in the title
#
# Figures:
#   cpu          every CPU sweep on one axis: aggregate throughput against the cores used,
#                which is the only axis all three sweeps share
#   threads      EnsembleThreads alone
#   distributed  EnsembleDistributed alone
#   multinode    EnsembleSplitThreads against EnsembleDistributed across nodes
#   gpu          GPU pusher throughput on uniform and 3D grid fields
#   overview     6-panel strong & weak scaling overview (CPU, multi-node, multi-GPU)
#   ladder       horizontal throughput ladder across CPU and GPU configurations
#   paper        render overview, ladder, and gpu figures into paper/method-draft/figures/
#
# From Julia, the same figures are available as
#
#   include("benchmark/plot_scaling.jl")
#   plot_scaling(:cpu)
#   plot_scaling(:gpu)
#
# Measurement scripts do not depend on CairoMakie, so run this with an environment that
# provides it.

using CairoMakie
using DelimitedFiles
using Printf

const BENCH_DIR = @__DIR__
# The docs figure belongs to the docs in the repository; a standalone copy of these
# scripts keeps it next to the measurements instead.
const FIG_DIR = isdir(joinpath(BENCH_DIR, "..", "docs")) ?
    joinpath(BENCH_DIR, "..", "docs", "src", "figures") : BENCH_DIR
const PAPER_FIG_DIR = isdir(joinpath(BENCH_DIR, "..", "paper", "method-draft", "figures")) ?
    joinpath(BENCH_DIR, "..", "paper", "method-draft", "figures") : BENCH_DIR

const DEFAULT_MACHINE = "Perlmutter"

# Mirrors ScalingCommon.CSV_HEADER. Checked on read so that a CSV from an older
# run_scaling.jl fails loudly instead of being silently misread.
const CSV_COLUMNS = [
    "mode", "units", "count", "workers", "threads_per_worker", "ensemble_alg",
    "particles", "steps", "median_s", "min_s", "max_s", "msteps_per_s",
]

# Written before the sample range was recorded; still accepted, with `min_s` and `max_s`
# equal to the median, so older measurements draw without error bars.
const LEGACY_CSV_COLUMNS = [
    "mode", "units", "count", "workers", "threads_per_worker", "ensemble_alg",
    "particles", "steps", "median_s", "msteps_per_s",
]

const INPUT_FILES = Dict(
    :threads => "threads_scaling.csv",
    :threads_weak => "threads_weak_scaling.csv",
    :distributed => "distributed_scaling.csv",
    :multinode => "multinode_scaling.csv",
    :multinode_weak => "multinode_weak_scaling.csv",
    :multigpu => "multigpu_scaling.csv",
    :multigpu_weak => "multigpu_weak_scaling.csv",
    :ladder => "throughput_ladder.csv",
    :gpu => "perlmutter-benchmark-result-gpu.md",
)

const OUTPUT_FILES = Dict(
    :threads => joinpath(BENCH_DIR, "threads_scaling.png"),
    :distributed => joinpath(BENCH_DIR, "distributed_scaling.png"),
    :multinode => joinpath(BENCH_DIR, "multinode_scaling.png"),
    :cpu => joinpath(FIG_DIR, "scaling_cpu.png"),
    :gpu => joinpath(FIG_DIR, "scaling_gpu.png"),
    :overview => joinpath(PAPER_FIG_DIR, "scaling_overview.png"),
    :ladder => joinpath(PAPER_FIG_DIR, "throughput_ladder.png"),
    :paper_gpu => joinpath(PAPER_FIG_DIR, "scaling_gpu.png"),
)

"""
    read_points(file; dir = BENCH_DIR) -> NamedTuple

Read a scaling CSV written by run_scaling.jl, with `file` relative to `dir`. Rows are
returned in file order, which run_scaling.jl already sorts by the swept count. An input
that holds only a header yields empty vectors. A file written before the sample range was
recorded is accepted with `min_s` and `max_s` equal to `median_s`, so it draws without
error bars.
"""
function read_points(file::AbstractString; dir::AbstractString = BENCH_DIR)
    path = isabspath(file) ? file : joinpath(dir, file)
    data = readdlm(path, ',')
    size(data, 1) < 2 && return empty_points()
    names = String.(data[1, :])
    legacy = names == LEGACY_CSV_COLUMNS
    names == CSV_COLUMNS || legacy || error(
        "$file was written by an older run_scaling.jl; columns $(names), " *
            "expected $(CSV_COLUMNS). Regenerate the measurements."
    )
    rows = data[2:end, :]
    particles_vec = Int.(Float64.(rows[:, 7]))
    steps_vec = Int.(Float64.(rows[:, 8]))
    median_s = Float64.(rows[:, 9])
    min_s = legacy ? median_s : Float64.(rows[:, 10])
    max_s = legacy ? median_s : Float64.(rows[:, 11])
    return (
        mode = String.(rows[:, 1]),
        units = String.(rows[:, 2]),
        count = Int.(Float64.(rows[:, 3])),
        workers = Int.(Float64.(rows[:, 4])),
        threads_per_worker = Int.(Float64.(rows[:, 5])),
        ensemble_alg = String.(rows[:, 6]),
        particles = particles_vec[1],
        particles_vec = particles_vec,
        steps = steps_vec[1],
        steps_vec = steps_vec,
        median_s = median_s,
        min_s = min_s,
        max_s = max_s,
    )
end

empty_points() = (
    mode = String[],
    units = String[],
    count = Int[],
    workers = Int[],
    threads_per_worker = Int[],
    ensemble_alg = String[],
    particles = 0,
    particles_vec = Int[],
    steps = 0,
    steps_vec = Int[],
    median_s = Float64[],
    min_s = Float64[],
    max_s = Float64[],
)

function ideal_line!(ax, counts)
    x = [minimum(counts), maximum(counts)]
    lines!(
        ax, x, Float64.(x);
        color = :black, linestyle = :dash, linewidth = 2, label = "Ideal Scaling"
    )
    return nothing
end

"""
    with_errorbars!(ax, x, y, y_low, y_high)

Draw asymmetric error bars spanning `y_low` to `y_high` at `x`. Nothing is drawn when both
bounds coincide with `y`, which is what a CSV measured before the sample range was recorded
produces, so those figures look exactly as they did.
"""
function with_errorbars!(ax, x, y, y_low, y_high)
    all(y_low .== y) && all(y_high .== y) && return nothing
    errorbars!(
        ax, x, y, y .- y_low, y_high .- y;
        color = :black, whiskerwidth = 10, linewidth = 1.5
    )
    return nothing
end

function mode_xlabel(mode::Symbol, data)
    mode == :threads && return "Number of Threads"
    mode == :distributed && return "Number of Workers"
    return "Number of Nodes ($(data.threads_per_worker[1]) threads per node)"
end

function mode_title(mode::Symbol)
    mode == :threads && return "Thread Strong Scaling"
    mode == :distributed && return "Distributed Strong Scaling"
    return "Multi-node Strong Scaling"
end

"""
    plot_mode(mode::Symbol; kwargs...)

Plot the speedup of every ensemble algorithm in one mode's CSV against the swept count.
`mode` selects the default input and output files. The thread and worker sweeps use a
log2 x-axis, the node sweep stays linear.

# Keywords
- `file`: CSV table to read, relative to the benchmark directory.
- `out_path`: file to save the figure to.
- `machine`: machine name shown in the title.
"""
function plot_mode(
        mode::Symbol;
        file = INPUT_FILES[mode], out_path = OUTPUT_FILES[mode],
        machine = DEFAULT_MACHINE, dir = BENCH_DIR
    )
    data = read_points(file; dir)
    isempty(data.count) && error("$file holds no measurements.")
    title = mode_title(mode)
    log_x = mode != :multinode

    fig = Figure(; size = (900, 520), fontsize = 20)
    ax = Axis(
        fig[1, 1];
        xscale = log_x ? log2 : identity,
        yscale = log2,
        xlabel = mode_xlabel(mode, data),
        ylabel = "Speedup",
        title = "$(title) ($(data.particles) Particles, $(data.steps) Steps on $(machine))",
        xticks = log_x ? data.count : sort(unique(data.count)),
        xminorticksvisible = true,
        yminorticksvisible = true,
    )

    for alg in unique(data.ensemble_alg)
        sel = data.ensemble_alg .== alg
        base = data.median_s[sel][1]
        y = base ./ data.median_s[sel]
        scatterlines!(ax, data.count[sel], y; label = alg, linewidth = 3, markersize = 14)
        with_errorbars!(
            ax, data.count[sel], y, base ./ data.max_s[sel], base ./ data.min_s[sel]
        )
    end
    ideal_line!(ax, data.count)

    axislegend(ax; position = :lt)

    mkpath(dirname(out_path))
    save(out_path, fig)
    println("$(title) plot saved to: ", out_path)
    return out_path
end

"""
    plot_cpu(; kwargs...)

Plot every CPU sweep on one axis: aggregate throughput against the number of cores used.
Throughput is a rate, so the single node sweeps and the multi-node sweep share an axis even
though they were measured separately. Each multi-node point contributes `threads_per_worker`
cores per node, so that series extends the axis past a single node.

A dashed line shows ideal scaling at the measured single-core rate for comparison.

# Keywords
- `out_path`: file to save the figure to.
- `machine`: machine name shown in the title.
"""
function plot_cpu(;
        out_path = OUTPUT_FILES[:cpu], machine = DEFAULT_MACHINE, dir = BENCH_DIR
    )
    for key in (:threads, :distributed, :multinode)
        f = INPUT_FILES[key]
        isfile(joinpath(dir, f)) ||
            error("$(f) is missing in $(dir); run `run_scaling.jl $(key)` first.")
    end
    threads = read_points(INPUT_FILES[:threads]; dir)
    dist = read_points(INPUT_FILES[:distributed]; dir)
    multi = read_points(INPUT_FILES[:multinode]; dir)
    isempty(threads.count) && error("threads_scaling.csv holds no measurements.")
    isempty(dist.count) && error("distributed_scaling.csv holds no measurements.")
    isempty(multi.count) && error("multinode_scaling.csv holds no measurements.")

    multi_cores = multi.count .* multi.threads_per_worker[1]
    series = (
        ("Multithreading, $(threads.particles) particles", threads.count, threads),
        ("Distributed, $(dist.particles) particles", dist.count, dist),
        ("Multi-node SplitThreads, $(multi.particles) particles", multi_cores, multi),
    )
    xticks = sort(unique(vcat([s[2] for s in series]...)))

    fig = Figure(; size = (1000, 450), fontsize = 19)
    ax = Axis(
        fig[1, 1];
        xscale = log2,
        yscale = log2,
        xlabel = "CPU Cores Used",
        ylabel = "Particle-steps per Second (millions)",
        title = "CPU Scaling Throughput on $(machine)",
        xticks = xticks,
        xminorticksvisible = true,
        yminorticksvisible = true,
    )

    for (label, x, data) in series
        total = data.particles * data.steps
        y = total ./ (data.median_s .* 1.0e6)
        scatterlines!(ax, x, y; label = label, linewidth = 3, markersize = 12)
        with_errorbars!(
            ax, x, y, total ./ (data.max_s .* 1.0e6), total ./ (data.min_s .* 1.0e6)
        )
    end

    base = threads.particles * threads.steps / (threads.median_s[1] * 1.0e6)
    ideal_x = [minimum(xticks), maximum(xticks)]
    lines!(
        ax, ideal_x, base .* Float64.(ideal_x);
        color = :black, linestyle = :dash, linewidth = 2, label = "Ideal (from 1 core)"
    )

    axislegend(ax; position = :lt)

    mkpath(dirname(out_path))
    save(out_path, fig)
    println("CPU throughput plot saved to: ", out_path)
    return out_path
end

plot_threads(; kwargs...) = plot_mode(:threads; kwargs...)

plot_distributed(; kwargs...) = plot_mode(:distributed; kwargs...)

plot_multinode(; kwargs...) = plot_mode(:multinode; kwargs...)

function parse_gpu_number(s::AbstractString)
    m = match(r"([0-9]+(?:\.[0-9]+)?)", s)
    return m === nothing ? NaN : parse(Float64, m.match)
end

function read_gpu_benchmark(file::AbstractString; dir::AbstractString = BENCH_DIR)
    filepath = isabspath(file) ? file : joinpath(dir, file)
    lines = readlines(filepath)

    gpu_device = "NVIDIA A100-SXM4-40GB"
    cpu_threads = "128"
    for line in lines
        occursin("[1] Analytical", line) && break
        if occursin("GPU Device:", line)
            gpu_device = strip(split(line, ":"; limit = 2)[2])
        elseif occursin("CPU Threads:", line)
            cpu_threads = strip(split(line, ":"; limit = 2)[2])
        end
    end

    analytical_n = Float64[]
    cpu_ser = Float64[]
    cpu_thr = Float64[]
    ka_cpu = Float64[]
    gpu_fp64 = Float64[]
    gpu_fp32 = Float64[]
    ka_cpu_raw = Float64[]
    gpu_fp64_raw = Float64[]
    gpu_fp32_raw = Float64[]

    grid_n = Float64[]
    grid_cpu_thr = Float64[]
    grid_ka_cpu = Float64[]
    grid_gpu = Float64[]
    grid_ka_cpu_raw = Float64[]
    grid_gpu_raw = Float64[]

    large_n = Float64[]
    large_gpu_fp64 = Float64[]
    large_gpu_fp32 = Float64[]
    large_gpu_fp32_raw = Float64[]

    mode = :none
    for line in lines
        s = strip(line)
        if occursin("[1] Analytical", s)
            mode = :s1_base
        elseif occursin("[2] 3D Grid", s)
            mode = :s2_base
        elseif occursin("[3] GPU-only large-scale", s)
            mode = :s3
        elseif occursin("[4] GPU kernel isolation", s)
            mode = :s4
        elseif occursin("Raw output", s)
            if mode in (:s1_base, :s1_other)
                mode = :s1_raw
            elseif mode in (:s2_base, :s2_other)
                mode = :s2_raw
            end
        elseif occursin("Speedup relative to", s) || occursin("Effective throughput", s)
            if mode in (:s1_base, :s1_raw)
                mode = :s1_other
            elseif mode in (:s2_base, :s2_raw)
                mode = :s2_other
            elseif mode == :s3
                mode = :s3_other
            end
        elseif occursin("|", s) && !occursin("Particles", s) && !occursin("Steps", s) &&
                !occursin("---", s)
            parts = strip.(split(s, "|"))
            if mode == :s1_base && length(parts) >= 6
                push!(analytical_n, parse_gpu_number(parts[1]))
                push!(cpu_ser, parse_gpu_number(parts[2]))
                push!(cpu_thr, parse_gpu_number(parts[3]))
                push!(ka_cpu, parse_gpu_number(parts[4]))
                push!(gpu_fp64, parse_gpu_number(parts[5]))
                push!(gpu_fp32, parse_gpu_number(parts[6]))
            elseif mode == :s1_raw && length(parts) >= 4
                push!(ka_cpu_raw, parse_gpu_number(parts[2]))
                push!(gpu_fp64_raw, parse_gpu_number(parts[3]))
                push!(gpu_fp32_raw, parse_gpu_number(parts[4]))
            elseif mode == :s2_base && length(parts) >= 4
                push!(grid_n, parse_gpu_number(parts[1]))
                push!(grid_cpu_thr, parse_gpu_number(parts[2]))
                push!(grid_ka_cpu, parse_gpu_number(parts[3]))
                push!(grid_gpu, parse_gpu_number(parts[4]))
            elseif mode == :s2_raw && length(parts) >= 3
                push!(grid_ka_cpu_raw, parse_gpu_number(parts[2]))
                push!(grid_gpu_raw, parse_gpu_number(parts[3]))
            elseif mode == :s3 && length(parts) >= 4
                push!(large_n, parse_gpu_number(parts[1]))
                push!(large_gpu_fp64, parse_gpu_number(parts[2]))
                push!(large_gpu_fp32, parse_gpu_number(parts[3]))
                push!(large_gpu_fp32_raw, parse_gpu_number(parts[4]))
            end
        end
    end

    return (
        gpu_device = gpu_device,
        cpu_threads = cpu_threads,
        analytical = (
            n = analytical_n, steps = 1000,
            cpu_ser = cpu_ser, cpu_thr = cpu_thr,
            ka_cpu = ka_cpu, ka_cpu_raw = ka_cpu_raw,
            gpu_fp64 = gpu_fp64, gpu_fp64_raw = gpu_fp64_raw,
            gpu_fp32 = gpu_fp32, gpu_fp32_raw = gpu_fp32_raw,
        ),
        grid = (
            n = grid_n, steps = 200,
            cpu_thr = grid_cpu_thr,
            ka_cpu = grid_ka_cpu, ka_cpu_raw = grid_ka_cpu_raw,
            gpu = grid_gpu, gpu_raw = grid_gpu_raw,
        ),
        large = (
            n = large_n, steps = 1000,
            gpu_fp64 = large_gpu_fp64,
            gpu_fp32 = large_gpu_fp32,
            gpu_fp32_raw = large_gpu_fp32_raw,
        ),
    )
end

"""
    plot_gpu(; kwargs...)

Plot GPU pusher throughput on uniform and 3D grid fields against particle count.

# Keywords
- `file`: markdown file holding benchmark output, relative to the benchmark directory.
- `out_path`: file to save the figure to.
- `machine`: machine name shown in the title.
"""
function plot_gpu(;
        file = INPUT_FILES[:gpu], out_path = OUTPUT_FILES[:gpu],
        machine = DEFAULT_MACHINE, dir = BENCH_DIR
    )
    data = read_gpu_benchmark(file; dir)
    fig = Figure(; size = (1000, 450), fontsize = 18)

    a = data.analytical
    lg = data.large
    tp(n, t_ms, steps) = (n .* steps) ./ (t_ms .* 1000.0)

    ax1 = Axis(
        fig[1, 1];
        xscale = log10,
        yscale = log10,
        xlabel = "Number of Particles",
        ylabel = "Throughput (M particle-steps/s)",
        title = "Analytical Field (1,000 Steps)",
        xticks = ([1.0e3, 1.0e4, 1.0e5, 1.0e6, 5.0e6], ["1k", "10k", "100k", "1M", "5M"]),
        xminorticksvisible = true,
        yminorticksvisible = true,
    )

    scatterlines!(
        ax1, a.n, tp(a.n, a.cpu_ser, a.steps);
        label = "CPU Serial (FP64)", color = :gray50, linestyle = :dot,
        linewidth = 2, markersize = 8
    )
    scatterlines!(
        ax1, a.n, tp(a.n, a.cpu_thr, a.steps);
        label = "CPU Threads ($(data.cpu_threads) thr)", color = :darkorange,
        linewidth = 2.5, markersize = 10
    )
    scatterlines!(
        ax1, a.n, tp(a.n, a.ka_cpu_raw, a.steps);
        label = "KA CPU ($(data.cpu_threads) thr, Raw)", color = :chocolate3,
        linestyle = :dash, linewidth = 2.5, markersize = 10
    )

    if !isempty(lg.n)
        fp64_n = vcat(a.n[1:2], lg.n)
        fp64_t = vcat(a.gpu_fp64[1:2], lg.gpu_fp64)
        scatterlines!(
            ax1, fp64_n, tp(fp64_n, fp64_t, 1000);
            label = "GPU FP64", color = :steelblue, linewidth = 2.5, markersize = 10
        )

        fp32_n = vcat(a.n[1:2], lg.n)
        fp32_t = vcat(a.gpu_fp32[1:2], lg.gpu_fp32)
        scatterlines!(
            ax1, fp32_n, tp(fp32_n, fp32_t, 1000);
            label = "GPU FP32", color = :teal, linewidth = 2.5, markersize = 10
        )

        fp32_raw_n = vcat(a.n[1:2], lg.n)
        fp32_raw_t = vcat(a.gpu_fp32_raw[1:2], lg.gpu_fp32_raw)
        scatterlines!(
            ax1, fp32_raw_n, tp(fp32_raw_n, fp32_raw_t, 1000);
            label = "GPU FP32 (Raw)", color = :forestgreen, linewidth = 3, markersize = 11
        )
    else
        scatterlines!(
            ax1, a.n, tp(a.n, a.gpu_fp64, a.steps);
            label = "GPU FP64", color = :steelblue, linewidth = 2.5, markersize = 10
        )
        scatterlines!(
            ax1, a.n, tp(a.n, a.gpu_fp32, a.steps);
            label = "GPU FP32", color = :teal, linewidth = 2.5, markersize = 10
        )
        scatterlines!(
            ax1, a.n, tp(a.n, a.gpu_fp32_raw, a.steps);
            label = "GPU FP32 (Raw)", color = :forestgreen, linewidth = 3, markersize = 11
        )
    end

    axislegend(ax1; position = :rb, labelsize = 12, backgroundcolor = (:white, 0.85))

    ax2 = Axis(
        fig[1, 2];
        xscale = log10,
        yscale = log10,
        xlabel = "Number of Particles",
        ylabel = "Throughput (M particle-steps/s)",
        title = "Numerical Field (32³ Grid, 200 Steps)",
        xticks = ([2.0e3, 1.0e4, 5.0e4], ["2k", "10k", "50k"]),
        yticks = [1.0e2, 1.0e3, 1.0e4],
        xminorticksvisible = true,
        yminorticksvisible = true,
    )

    g = data.grid
    scatterlines!(
        ax2, g.n, tp(g.n, g.cpu_thr, g.steps);
        label = "CPU Threads ($(data.cpu_threads) thr)", color = :darkorange,
        linewidth = 2.5, markersize = 10
    )
    scatterlines!(
        ax2, g.n, tp(g.n, g.ka_cpu, g.steps);
        label = "KA CPU ($(data.cpu_threads) thr)", color = :chocolate3,
        linewidth = 2.5, markersize = 10
    )
    scatterlines!(
        ax2, g.n, tp(g.n, g.ka_cpu_raw, g.steps);
        label = "KA CPU ($(data.cpu_threads) thr, Raw)", color = :chocolate3,
        linestyle = :dash, linewidth = 2.5, markersize = 10
    )
    scatterlines!(
        ax2, g.n, tp(g.n, g.gpu, g.steps);
        label = "GPU (FP32)", color = :teal, linewidth = 2.5, markersize = 10
    )
    scatterlines!(
        ax2, g.n, tp(g.n, g.gpu_raw, g.steps);
        label = "GPU (FP32 Raw)", color = :forestgreen, linewidth = 3, markersize = 11
    )

    ylims!(ax2, 70, 25000)
    axislegend(ax2; position = :lt, labelsize = 12, backgroundcolor = (:white, 0.85))

    Label(
        fig[0, :], "GPU Throughput on $(machine) ($(data.gpu_device))";
        fontsize = 20, font = :bold
    )

    mkpath(dirname(out_path))
    save(out_path, fig)
    println("GPU throughput plot saved to: ", out_path)
    return out_path
end

function format_commas(n::Integer)
    s = string(abs(n))
    chunks = String[]
    i = length(s)
    while i > 0
        lo = max(1, i - 2)
        pushfirst!(chunks, s[lo:i])
        i = lo - 1
    end
    return (n < 0 ? "-" : "") * join(chunks, ",")
end

function format_particles(n::Integer)
    if n >= (1 << 18) && ispow2(n)
        k = trailing_zeros(n)
        sup = replace(
            string(k),
            '0' => '⁰', '1' => '¹', '2' => '²', '3' => '³', '4' => '⁴',
            '5' => '⁵', '6' => '⁶', '7' => '⁷', '8' => '⁸', '9' => '⁹',
        )
        return "2$sup"
    end
    return format_commas(n)
end

function _select_alg(data, alg::AbstractString)
    sel = data.ensemble_alg .== alg
    any(sel) || error("Algorithm '$alg' not found in dataset.")
    return (
        count = data.count[sel],
        threads_per_worker = data.threads_per_worker[sel],
        particles = data.particles_vec[sel][1],
        particles_vec = data.particles_vec[sel],
        steps = data.steps_vec[sel][1],
        steps_vec = data.steps_vec[sel],
        median_s = data.median_s[sel],
        min_s = data.min_s[sel],
        max_s = data.max_s[sel],
    )
end

function _panel_note!(ax, text_str::AbstractString)
    return text!(
        ax, 0.96, 0.06;
        text = text_str, space = :relative,
        align = (:right, :bottom), fontsize = 18, color = :gray15
    )
end

function _read_required(key::Symbol, dir::AbstractString, hint::AbstractString)
    f = INPUT_FILES[key]
    path = joinpath(dir, f)
    isfile(path) || error("$f is missing in $dir; run `$hint` first.")
    data = read_points(f; dir)
    isempty(data.count) && error("$f holds no measurements.")
    return data
end

"""
    plot_overview(; dir = BENCH_DIR, out_path = OUTPUT_FILES[:overview],
                  machine = DEFAULT_MACHINE)

Render the 6-panel strong (top) and weak (bottom) scaling overview across single-node CPU,
multi-node CPU, and single-node multi-GPU measurements (`scaling_overview.png`).
"""
function plot_overview(;
        dir = BENCH_DIR, out_path = OUTPUT_FILES[:overview], machine = DEFAULT_MACHINE
    )
    threads = _read_required(:threads, dir, "run_scaling.jl threads")
    dist = _read_required(:distributed, dir, "run_scaling.jl distributed")
    multi_raw = _read_required(:multinode, dir, "run_scaling.jl multinode")
    multi = _select_alg(multi_raw, "SplitThreads")
    mgpu = _read_required(:multigpu, dir, "run_scaling.jl multigpu")

    threads_w = _read_required(:threads_weak, dir, "run_scaling.jl threads-weak")
    multi_w_raw = _read_required(:multinode_weak, dir, "run_scaling.jl multinode-weak")
    multi_w = _select_alg(multi_w_raw, "SplitThreads")
    mgpu_w = _read_required(:multigpu_weak, dir, "run_scaling.jl multigpu-weak")

    c_thr = colorant"#1f77b4"
    c_dst = colorant"#e6550d"
    c_spl = colorant"#1b9e77"
    c_gpu = colorant"#e69f00"

    fig = Figure(; size = (1320, 860), fontsize = 20, figure_padding = (14, 18, 14, 14))
    grid = fig[2, 1] = GridLayout()

    # --- Top row: strong scaling ---
    ax_a = Axis(
        grid[1, 1];
        xscale = log2, yscale = log2,
        title = "(a) Cores, single CPU node",
        subtitle = "strong · $(format_particles(threads.particles)) particles",
        xlabel = "cores", ylabel = "speedup T₁ / Tₙ",
        xticks = threads.count, yticks = threads.count,
        titlesize = 21, subtitlesize = 18, subtitlecolor = :gray35,
        xlabelsize = 21, ylabelsize = 20,
        xticklabelsize = 19, yticklabelsize = 19,
    )
    s_thr = threads.median_s[1] ./ threads.median_s
    s_dst = dist.median_s[1] ./ dist.median_s
    ideal_a = Float64.([minimum(threads.count), maximum(threads.count)])
    lines!(ax_a, ideal_a, ideal_a; color = :gray50, linestyle = :dot, linewidth = 2)
    scatterlines!(
        ax_a, threads.count, s_thr;
        color = c_thr, marker = :circle, markersize = 10, linewidth = 2.6
    )
    with_errorbars!(
        ax_a, threads.count, s_thr,
        threads.median_s[1] ./ threads.max_s, threads.median_s[1] ./ threads.min_s
    )
    scatterlines!(
        ax_a, dist.count, s_dst;
        color = c_dst, marker = :rect, markersize = 9, linewidth = 2.6
    )
    with_errorbars!(
        ax_a, dist.count, s_dst,
        dist.median_s[1] ./ dist.max_s, dist.median_s[1] ./ dist.min_s
    )
    max_c = threads.count[end]
    _panel_note!(
        ax_a,
        @sprintf(
            "at %d cores\nThreads %.1f× (%.0f%%)\nDistributed %.1f× (%.0f%%)",
            max_c, s_thr[end], 100 * s_thr[end] / max_c,
            s_dst[end], 100 * s_dst[end] / dist.count[end]
        )
    )

    tpw = multi.threads_per_worker[1]
    ax_b = Axis(
        grid[1, 2];
        xscale = log2, yscale = log2,
        title = "(b) CPU nodes, $(tpw) cores each",
        subtitle = "strong · $(format_particles(multi.particles)) particles",
        xlabel = "nodes",
        xticks = multi.count, yticks = multi.count,
        titlesize = 21, subtitlesize = 18, subtitlecolor = :gray35,
        xlabelsize = 21, ylabelsize = 20,
        xticklabelsize = 19, yticklabelsize = 19,
    )
    s_mul = multi.median_s[1] ./ multi.median_s
    ideal_b = Float64.([minimum(multi.count), maximum(multi.count)])
    lines!(ax_b, ideal_b, ideal_b; color = :gray50, linestyle = :dot, linewidth = 2)
    scatterlines!(
        ax_b, multi.count, s_mul;
        color = c_spl, marker = :diamond, markersize = 10, linewidth = 2.6
    )
    with_errorbars!(
        ax_b, multi.count, s_mul,
        multi.median_s[1] ./ multi.max_s, multi.median_s[1] ./ multi.min_s
    )
    _panel_note!(
        ax_b,
        @sprintf(
            "at %d nodes\n%.1f× (%.0f%%)",
            multi.count[end], s_mul[end], 100 * s_mul[end] / multi.count[end]
        )
    )

    ax_c = Axis(
        grid[1, 3];
        xscale = log2, yscale = log2,
        title = "(c) A100 GPUs, single node",
        subtitle = "strong · $(format_particles(mgpu.particles)) particles",
        xlabel = "GPUs",
        xticks = mgpu.count, yticks = mgpu.count,
        titlesize = 21, subtitlesize = 18, subtitlecolor = :gray35,
        xlabelsize = 21, ylabelsize = 20,
        xticklabelsize = 19, yticklabelsize = 19,
    )
    s_gpu = mgpu.median_s[1] ./ mgpu.median_s
    ideal_c = Float64.([minimum(mgpu.count), maximum(mgpu.count)])
    lines!(ax_c, ideal_c, ideal_c; color = :gray50, linestyle = :dot, linewidth = 2)
    scatterlines!(
        ax_c, mgpu.count, s_gpu;
        color = c_gpu, marker = :utriangle, markersize = 11, linewidth = 2.6
    )
    with_errorbars!(
        ax_c, mgpu.count, s_gpu,
        mgpu.median_s[1] ./ mgpu.max_s, mgpu.median_s[1] ./ mgpu.min_s
    )
    _panel_note!(
        ax_c,
        @sprintf(
            "at %d GPUs\n%.1f× (%.0f%%)",
            mgpu.count[end], s_gpu[end], 100 * s_gpu[end] / mgpu.count[end]
        )
    )

    # --- Bottom row: weak scaling efficiency T_1 / T_n ---
    ppc = round(Int, threads_w.particles_vec[1] / threads_w.count[1])
    ax_d = Axis(
        grid[2, 1];
        xscale = log2,
        title = "(d) Cores, single CPU node",
        subtitle = "weak · $(format_particles(ppc)) particles per core",
        xlabel = "cores", ylabel = "weak-scaling efficiency T₁ / Tₙ",
        xticks = threads_w.count, yticks = [0.25, 0.5, 0.75, 1.0],
        titlesize = 21, subtitlesize = 18, subtitlecolor = :gray35,
        xlabelsize = 21, ylabelsize = 20,
        xticklabelsize = 19, yticklabelsize = 19,
    )
    e_thr = threads_w.median_s[1] ./ threads_w.median_s
    hlines!(ax_d, [1.0]; color = :gray50, linestyle = :dot, linewidth = 2)
    scatterlines!(
        ax_d, threads_w.count, e_thr;
        color = c_thr, marker = :circle, markersize = 10, linewidth = 2.6
    )
    with_errorbars!(
        ax_d, threads_w.count, e_thr,
        threads_w.median_s[1] ./ threads_w.max_s, threads_w.median_s[1] ./ threads_w.min_s
    )
    ylims!(ax_d, 0.0, 1.12)
    _panel_note!(
        ax_d,
        @sprintf("at %d cores\nefficiency %.0f%%", threads_w.count[end], 100 * e_thr[end])
    )

    ppn = round(Int, multi_w.particles_vec[1] / multi_w.count[1])
    ax_e = Axis(
        grid[2, 2];
        xscale = log2,
        title = "(e) CPU nodes, $(multi_w.threads_per_worker[1]) cores each",
        subtitle = "weak · $(format_particles(ppn)) particles per node",
        xlabel = "nodes",
        xticks = multi_w.count, yticks = [0.25, 0.5, 0.75, 1.0],
        titlesize = 21, subtitlesize = 18, subtitlecolor = :gray35,
        xlabelsize = 21, ylabelsize = 20,
        xticklabelsize = 19, yticklabelsize = 19,
    )
    e_mul = multi_w.median_s[1] ./ multi_w.median_s
    hlines!(ax_e, [1.0]; color = :gray50, linestyle = :dot, linewidth = 2)
    scatterlines!(
        ax_e, multi_w.count, e_mul;
        color = c_spl, marker = :diamond, markersize = 10, linewidth = 2.6
    )
    with_errorbars!(
        ax_e, multi_w.count, e_mul,
        multi_w.median_s[1] ./ multi_w.max_s, multi_w.median_s[1] ./ multi_w.min_s
    )
    ylims!(ax_e, 0.0, 1.12)
    _panel_note!(
        ax_e,
        @sprintf("at %d nodes\nefficiency %.0f%%", multi_w.count[end], 100 * e_mul[end])
    )

    ppg = round(Int, mgpu_w.particles_vec[1] / mgpu_w.count[1])
    ax_f = Axis(
        grid[2, 3];
        xscale = log2,
        title = "(f) A100 GPUs, single node",
        subtitle = "weak · $(format_particles(ppg)) particles per GPU",
        xlabel = "GPUs",
        xticks = mgpu_w.count, yticks = [0.25, 0.5, 0.75, 1.0],
        titlesize = 21, subtitlesize = 18, subtitlecolor = :gray35,
        xlabelsize = 21, ylabelsize = 20,
        xticklabelsize = 19, yticklabelsize = 19,
    )
    e_gpu = mgpu_w.median_s[1] ./ mgpu_w.median_s
    hlines!(ax_f, [1.0]; color = :gray50, linestyle = :dot, linewidth = 2)
    scatterlines!(
        ax_f, mgpu_w.count, e_gpu;
        color = c_gpu, marker = :utriangle, markersize = 11, linewidth = 2.6
    )
    with_errorbars!(
        ax_f, mgpu_w.count, e_gpu,
        mgpu_w.median_s[1] ./ mgpu_w.max_s, mgpu_w.median_s[1] ./ mgpu_w.min_s
    )
    ylims!(ax_f, 0.0, 1.12)
    _panel_note!(
        ax_f,
        @sprintf("at %d GPUs\nefficiency %.0f%%", mgpu_w.count[end], 100 * e_gpu[end])
    )

    leg_elems = [
        [
            LineElement(; color = c_thr, linewidth = 2.6),
            MarkerElement(; color = c_thr, marker = :circle, markersize = 10),
        ],
        [
            LineElement(; color = c_dst, linewidth = 2.6),
            MarkerElement(; color = c_dst, marker = :rect, markersize = 9),
        ],
        [
            LineElement(; color = c_spl, linewidth = 2.6),
            MarkerElement(; color = c_spl, marker = :diamond, markersize = 10),
        ],
        [
            LineElement(; color = c_gpu, linewidth = 2.6),
            MarkerElement(; color = c_gpu, marker = :utriangle, markersize = 11),
        ],
        LineElement(; color = :gray50, linestyle = :dot, linewidth = 2),
    ]
    leg_labels = [
        "EnsembleThreads", "EnsembleDistributed", "EnsembleSplitThreads",
        "native kernel, CUDA", "ideal",
    ]
    Legend(
        fig[1, 1], leg_elems, leg_labels;
        orientation = :horizontal, framevisible = false, labelsize = 19, colgap = 18
    )
    rowgap!(fig.layout, 10)
    colgap!(grid, 20)
    rowgap!(grid, 28)

    mkpath(dirname(out_path))
    save(out_path, fig; px_per_unit = 3)
    println("Scaling overview plot saved to: ", out_path)
    return out_path
end

function _row_throughput(data, idx::Int)
    return data.particles_vec[idx] * data.steps_vec[idx] / (data.median_s[idx] * 1.0e6)
end

"""
    plot_ladder(; dir = BENCH_DIR, out_path = OUTPUT_FILES[:ladder],
                machine = DEFAULT_MACHINE)

Render the horizontal throughput ladder comparing single-core serial, single-node CPU,
multi-node CPU, KernelAbstractions CPU, single-GPU, and multi-GPU runs
(`throughput_ladder.png`).
"""
function plot_ladder(;
        dir = BENCH_DIR, out_path = OUTPUT_FILES[:ladder], machine = DEFAULT_MACHINE
    )
    threads = _read_required(:threads, dir, "run_scaling.jl threads")
    dist = _read_required(:distributed, dir, "run_scaling.jl distributed")
    multi_raw = _read_required(:multinode, dir, "run_scaling.jl multinode")
    multi = _select_alg(multi_raw, "SplitThreads")
    mgpu = _read_required(:multigpu, dir, "run_scaling.jl multigpu")
    ladder = _read_required(:ladder, dir, "run_scaling.jl ladder")

    c_thr = colorant"#1f77b4"
    c_dst = colorant"#e6550d"
    c_spl = colorant"#1b9e77"
    c_ka = colorant"#e377c2"
    c_gpu = colorant"#e69f00"

    bars = NamedTuple{
        (:label, :tp, :color, :is_gpu), Tuple{String, Float64, typeof(c_thr), Bool},
    }[]
    base_tp = _row_throughput(threads, 1)

    push!(
        bars,
        (;
            label = "Serial, 1 core · $(format_particles(threads.particles_vec[1]))",
            tp = base_tp, color = c_thr, is_gpu = false,
        ),
    )
    n_dst_str = format_particles(dist.particles_vec[end])
    push!(
        bars,
        (;
            label = "EnsembleDistributed, $(dist.count[end]) workers · $(n_dst_str)",
            tp = _row_throughput(dist, length(dist.count)), color = c_dst, is_gpu = false,
        ),
    )
    n_thr_str = format_particles(threads.particles_vec[end])
    push!(
        bars,
        (;
            label = "EnsembleThreads, $(threads.count[end]) threads · $(n_thr_str)",
            tp = _row_throughput(threads, length(threads.count)), color = c_thr,
            is_gpu = false,
        ),
    )

    # Extra single-node CPU rows from throughput_ladder.csv
    idx_thr_lg = findfirst(==("Threads"), ladder.ensemble_alg)
    if idx_thr_lg !== nothing
        n_lg = format_particles(ladder.particles_vec[idx_thr_lg])
        push!(
            bars,
            (;
                label = "EnsembleThreads, $(ladder.count[idx_thr_lg]) threads · $(n_lg)",
                tp = _row_throughput(ladder, idx_thr_lg), color = c_thr, is_gpu = false,
            ),
        )
    end

    n_mul1 = format_particles(multi.particles_vec[1])
    push!(
        bars,
        (;
            label = "EnsembleSplitThreads, 1 node · $(n_mul1)",
            tp = _row_throughput(multi, 1), color = c_spl, is_gpu = false,
        ),
    )
    n_muln = format_particles(multi.particles_vec[end])
    push!(
        bars,
        (;
            label = "EnsembleSplitThreads, $(multi.count[end]) nodes · $(n_muln)",
            tp = _row_throughput(multi, length(multi.count)), color = c_spl, is_gpu = false,
        ),
    )

    idx_ka = findfirst(==("KernelCPURaw"), ladder.ensemble_alg)
    if idx_ka !== nothing
        n_ka = format_particles(ladder.particles_vec[idx_ka])
        push!(
            bars,
            (;
                label = "Native kernel, CPU backend, $(ladder.count[idx_ka]) threads · " *
                    "$(n_ka)",
                tp = _row_throughput(ladder, idx_ka), color = c_ka, is_gpu = false,
            ),
        )
    end

    # GPU rows from throughput_ladder.csv and multigpu_scaling.csv
    idx_g_sol = findfirst(
        a -> startswith(a, "Kernel") && a != "KernelCPURaw" && !endswith(a, "Raw"),
        ladder.ensemble_alg
    )
    if idx_g_sol !== nothing
        n_gs = format_particles(ladder.particles_vec[idx_g_sol])
        push!(
            bars,
            (;
                label = "1 GPU, ODESolution output · $(n_gs)",
                tp = _row_throughput(ladder, idx_g_sol), color = c_gpu, is_gpu = true,
            ),
        )
    end

    idx_g_raw = findfirst(
        a -> startswith(a, "Kernel") && a != "KernelCPURaw" && endswith(a, "Raw"),
        ladder.ensemble_alg
    )
    if idx_g_raw !== nothing
        n_gr = format_particles(ladder.particles_vec[idx_g_raw])
        push!(
            bars,
            (;
                label = "1 GPU, raw output · $(n_gr)",
                tp = _row_throughput(ladder, idx_g_raw), color = c_gpu, is_gpu = true,
            ),
        )
    end

    push!(
        bars,
        (;
            label = "1 GPU, raw output · $(format_particles(mgpu.particles_vec[1]))",
            tp = _row_throughput(mgpu, 1), color = c_gpu, is_gpu = true,
        ),
    )
    if length(mgpu.count) > 1
        n_mgn = format_particles(mgpu.particles_vec[end])
        push!(
            bars,
            (;
                label = "$(mgpu.count[end]) GPUs (1 node), raw output · $(n_mgn)",
                tp = _row_throughput(mgpu, length(mgpu.count)),
                color = c_gpu, is_gpu = true,
            ),
        )
    end

    n = length(bars)
    ys = collect(n:-1:1)
    tps = [b.tp for b in bars]
    labels = [b.label for b in bars]
    colors = [b.color for b in bars]

    fig = Figure(; size = (1180, 520), fontsize = 15, figure_padding = (16, 28, 16, 16))
    ax = Axis(
        fig[1, 1];
        xscale = log10,
        xlabel = "Throughput, million particle-steps per second " *
            "(log scale; label: value · speedup over 1-core serial)",
        yticks = (ys, labels),
        xticks = [1.0e2, 1.0e4, 1.0e6],
        xgridvisible = true, ygridvisible = false,
        topspinevisible = false, rightspinevisible = false, leftspinevisible = false,
        yticksvisible = false,
    )

    x_lo = minimum(tps) * 0.5
    barplot!(ax, ys, tps; direction = :x, fillto = x_lo, color = colors, gap = 0.28)
    for (y, tp) in zip(ys, tps)
        sp = tp / base_tp
        sp_str = sp >= 100 ? format_commas(round(Int, sp)) : @sprintf("%.1f", sp)
        tp_str = tp >= 100 ? format_commas(round(Int, tp)) : @sprintf("%.1f", tp)
        text!(
            ax, tp * 1.18, y;
            text = "$(tp_str) · $(sp_str)×", align = (:left, :center), fontsize = 14
        )
    end

    first_gpu = findfirst(b -> b.is_gpu, bars)
    if first_gpu !== nothing && first_gpu > 1
        hlines!(ax, [n - first_gpu + 1.5]; color = :gray70, linewidth = 1.2)
    end

    xlims!(ax, x_lo, maximum(tps) * 35.0)
    ylims!(ax, 0.3, n + 0.7)

    mkpath(dirname(out_path))
    save(out_path, fig; px_per_unit = 3)
    println("Throughput ladder plot saved to: ", out_path)
    return out_path
end

function plot_paper(; dir = BENCH_DIR, machine = DEFAULT_MACHINE)
    plot_overview(; dir, out_path = OUTPUT_FILES[:overview], machine)
    plot_ladder(; dir, out_path = OUTPUT_FILES[:ladder], machine)
    plot_gpu(; dir, out_path = OUTPUT_FILES[:paper_gpu], machine)
    return PAPER_FIG_DIR
end

const PLOT_METHODS = Dict(
    :threads => plot_threads,
    :distributed => plot_distributed,
    :multinode => plot_multinode,
    :cpu => plot_cpu,
    :gpu => plot_gpu,
    :overview => plot_overview,
    :ladder => plot_ladder,
    :paper => plot_paper,
)

const DOCS_METHOD_NAMES = ["cpu", "threads", "distributed", "multinode", "gpu"]
const METHOD_NAMES = vcat(DOCS_METHOD_NAMES, ["overview", "ladder", "paper"])

"""
    plot_scaling(method::Symbol; kwargs...)

Draw one of the scaling figures, forwarding keyword arguments to its plotting function.
Use `:cpu` for CPU core scaling, `:gpu` for GPU pusher scaling, `:overview` for the
6-panel strong/weak scaling overview, `:ladder` for the throughput ladder, `:paper` for
all manuscript scaling figures, or `:threads`, `:distributed` and `:multinode` for a
single ensemble mode.
"""
function plot_scaling(method::Symbol; kwargs...)
    plot = get(PLOT_METHODS, method) do
        error("Unknown plot method $(method); choose one of $(join(METHOD_NAMES, ", ")).")
    end
    return plot(; kwargs...)
end

function parse_args(args)
    methods = Symbol[]
    options = Dict{Symbol, String}()
    for arg in args
        if arg in METHOD_NAMES
            push!(methods, Symbol(arg))
        elseif arg == "all"
            push!(methods, :all)
        elseif startswith(arg, "--out=")
            options[:out_path] = split(arg, "="; limit = 2)[2]
        elseif startswith(arg, "--file=")
            options[:file] = split(arg, "="; limit = 2)[2]
        elseif startswith(arg, "--dir=")
            options[:dir] = split(arg, "="; limit = 2)[2]
        elseif startswith(arg, "--machine=")
            options[:machine] = split(arg, "="; limit = 2)[2]
        else
            error("Unrecognized argument: $(arg). See the header of this file.")
        end
    end

    if isempty(methods)
        push!(methods, :cpu)
    elseif :all in methods
        haskey(options, :out_path) &&
            error("--out is ambiguous for `all`; plot one method at a time.")
        haskey(options, :file) &&
            error("--file is ambiguous for `all`; plot one method at a time.")
        methods = Symbol.(DOCS_METHOD_NAMES)
    end
    return methods, options
end

function main(args = ARGS)
    methods, options = parse_args(args)
    for method in methods
        plot_scaling(method; options...)
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
