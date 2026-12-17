#!/bin/bash
#SBATCH -A prio_ey239
#SBATCH --job-name=float32-omip-benchmark
#SBATCH --partition=priority_gpu
#SBATCH --gpus=h200:1
#SBATCH --time=03:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=16G
#SBATCH --exclude=a1127u05n01
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --array=0-1

# Step times of a Float64 member and a treated Float32 member with and without prefetched forcing, asynchronous
# output, the conservation record and any output at all (see benchmark_variants.jl). Submit from this directory:
#
#   sbatch submit_benchmark.sh
#   DAYS=30 VARIANTS=baseline,no_output sbatch submit_benchmark.sh
#   BENCHMARK_ENVIRONMENT=performance VARIANTS=no_output,graphs,stored_banded,graphs_stored_banded sbatch submit_benchmark.sh
#
# The environment in ./performance has the Oceananigans and ClimaSeaIce branches with the optimizations of the
# OAEMIP runs; instantiate it on a GPU node first.

members=("Float64 standard" "Float32 treated")

IDX=${SLURM_ARRAY_TASK_ID:-0}

[ -d data/JRA55 ] || { echo "no ./data: run 'bash link_data.sh' first"; exit 1; }
export NUMERICALEARTH_DATA_DIRECTORY=$(pwd)/data
export SINGLE_PRECISION_FORCING=$NUMERICALEARTH_DATA_DIRECTORY/JRA55
export SINGLE_PRECISION_OUTPUT=${SINGLE_PRECISION_OUTPUT:-/nfs/roberts/pi/pi_ey239/js5256/output/float32_omip_benchmark}

module purge
module load Julia

echo "[$IDX] ${members[$IDX]} benchmark on $(hostname), output in $SINGLE_PRECISION_OUTPUT"
nvidia-smi --query-gpu=name,driver_version --format=csv

julia --project=${BENCHMARK_ENVIRONMENT:-.} --threads=4 --gcthreads=4,1 benchmark_variants.jl ${members[$IDX]} ${DAYS:-90} $VARIANTS
