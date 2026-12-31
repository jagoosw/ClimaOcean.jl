#!/bin/bash
#SBATCH -A prio_ey239
#SBATCH --job-name=float32-omip-instantiate
#SBATCH --partition=priority_gpu
#SBATCH --gpus=h200:1
#SBATCH --time=2:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=16G
#SBATCH --exclude=a1127u05n01
#SBATCH --output=logs/%x-%j.out

# Instantiate and precompile the environment on a GPU node, so that CUDA precompiles for the GPU the members
# run on. Submit from this directory, once, before `submit_members.sh`:
#
#   mkdir -p logs && sbatch instantiate.sh
#
# Needs network access for the package registry and the branches on GitHub.

set -euo pipefail

module purge
module load Julia

nvidia-smi --query-gpu=name,driver_version --format=csv
export JULIA_NUM_PRECOMPILE_TASKS=8

# MEMBER_ENVIRONMENT names another environment directory, such as residual_fix; UPDATE=true moves it to the tips of
# the branches it follows, and UPDATE_PACKAGE=Oceananigans moves that package alone (or several, separated by commas) and keeps the
# rest of a manifest copied from another environment
environment=${MEMBER_ENVIRONMENT:-.}

[ "${UPDATE:-false}" = true ] && julia --project=$environment -e 'using Pkg; Pkg.update()'
[ -n "${UPDATE_PACKAGE:-}" ] && julia --project=$environment -e 'using Pkg; Pkg.update(String.(split(ENV["UPDATE_PACKAGE"], ",")))'

julia --project=$environment -e 'using Pkg; Pkg.instantiate(); Pkg.precompile(); Pkg.status()'
julia --project=$environment -e 'using CUDA; CUDA.precompile_runtime(); CUDA.versioninfo()'
julia --project=$environment -e 'using ClimaOcean, SeawaterPolynomials; println("loaded")'
