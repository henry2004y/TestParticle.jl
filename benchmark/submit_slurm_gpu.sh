#!/bin/bash
#SBATCH --job-name=TP_gpu_bench
#SBATCH --constraint=gpu
#SBATCH --output=res_gpu_%j.txt
#SBATCH --error=err_gpu_%j.txt
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=128
#SBATCH --gpus-per-node=4
#SBATCH --time=01:00:00
#SBATCH --qos=regular

# Batch wrapper for Perlmutter GPU benchmarks (4x NVIDIA A100-SXM4-40GB per node).
#
# Usage:
#   sbatch submit_slurm_gpu.sh compare            # single-GPU + CPU backend table
#   sbatch submit_slurm_gpu.sh multigpu [1 2 4]   # strong scaling across GPUs
#   sbatch submit_slurm_gpu.sh multigpu-weak      # weak scaling across GPUs
#   sbatch submit_slurm_gpu.sh ladder             # single-node CPU/GPU ladder points
#   sbatch submit_slurm_gpu.sh all                # run all four modes in one job
#
# Add `--account=<project>` (and override --qos/--time/--gpus-per-node) on the sbatch
# command line as needed.
#
# `CUDA.jl` is deliberately not a hard dependency of benchmark/Project.toml so CPU-only
# machines stay lightweight. On Perlmutter, either:
#   1. Install CUDA in a stacked environment (e.g. `@cuda`) and set
#        TP_GPU_ENV=@cuda sbatch submit_slurm_gpu.sh all
#   2. Or create a benchmark environment that includes CUDA and pass it via TP_PROJECT.
#
# Environment overrides:
#   TP_GPU_BACKEND=CUDA        GPU backend package (CUDA, AMDGPU, Metal, oneAPI)
#   TP_GPU_ENV=@cuda           Optional stacked Julia env appended to JULIA_LOAD_PATH
#   TP_PROJECT=<path>          Julia project providing TestParticle and BorisPushers
#   TP_CPU_THREADS=128         Julia threads for compare_boris_backends.jl and ladder
#   TP_BENCH_DIR=<path>        Directory holding the benchmark scripts
#   TP_BENCH_OUT_DIR=<path>    Output directory for CSV/markdown files (default: BENCH_DIR)

if [ $# -eq 0 ]; then
    echo "Usage: sbatch submit_slurm_gpu.sh <compare|multigpu|multigpu-weak|ladder|all> [args...]" >&2
    exit 2
fi

MODE="$1"
shift

GPU_BACKEND="${TP_GPU_BACKEND:-CUDA}"
CPU_THREADS="${TP_CPU_THREADS:-128}"
export TP_GPU_BACKEND="$GPU_BACKEND"
export JULIA_NUM_THREADS=1

echo "Nodes: ${SLURM_JOB_NUM_NODES:-1}, GPUs/node: ${SLURM_GPUS_ON_NODE:-4}, CPUs/task: ${SLURM_CPUS_PER_TASK:-128}"
echo "Mode: $MODE, Backend: $GPU_BACKEND, CPU threads (single-process): $CPU_THREADS"

module load julia
export PATH=/global/homes/h/hyzhou/.juliaup/bin/:$PATH

if [ -n "$TP_GPU_ENV" ]; then
    export JULIA_LOAD_PATH="@:@v#.#:@stdlib:${TP_GPU_ENV}"
fi

if [ -n "$TP_BENCH_DIR" ]; then
    BENCH_DIR="$TP_BENCH_DIR"
elif [ -n "$SLURM_SUBMIT_DIR" ]; then
    BENCH_DIR="$SLURM_SUBMIT_DIR"
else
    BENCH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
fi

OUT_DIR="${TP_BENCH_OUT_DIR:-$BENCH_DIR}"
mkdir -p "$OUT_DIR"

PROJECT="${TP_PROJECT:-}"
if [ -z "$PROJECT" ] && [ -f "$BENCH_DIR/Project.toml" ]; then
    PROJECT="$BENCH_DIR"
fi

if [ -n "$PROJECT" ]; then
    echo "Project: $PROJECT"
    JULIA_PROJ_FLAG="--project=$PROJECT"
else
    echo "Project: <julia default environment>"
    JULIA_PROJ_FLAG=""
fi

run_compare() {
    local out_md="$OUT_DIR/perlmutter-benchmark-result-gpu.md"
    echo "=== Running compare_boris_backends.jl ($GPU_BACKEND) -> $out_md ==="
    julia $JULIA_PROJ_FLAG -t "$CPU_THREADS" "$BENCH_DIR/compare_boris_backends.jl" "$GPU_BACKEND" \
        | tee "$out_md"
}

run_scaling_mode() {
    local submode="$1"
    shift
    echo "=== Running run_scaling.jl $submode $* ==="
    if [ "$submode" = "ladder" ]; then
        julia $JULIA_PROJ_FLAG -t "$CPU_THREADS" "$BENCH_DIR/run_scaling.jl" "$submode" "$@"
    else
        julia $JULIA_PROJ_FLAG "$BENCH_DIR/run_scaling.jl" "$submode" "$@"
    fi
}

case "$MODE" in
    compare)
        run_compare
        ;;
    multigpu|multigpu-weak|ladder)
        run_scaling_mode "$MODE" "$@"
        ;;
    all)
        run_compare
        run_scaling_mode multigpu
        run_scaling_mode multigpu-weak
        run_scaling_mode ladder
        ;;
    *)
        echo "Unknown mode '$MODE'; choose compare, multigpu, multigpu-weak, ladder, or all." >&2
        exit 2
        ;;
esac
