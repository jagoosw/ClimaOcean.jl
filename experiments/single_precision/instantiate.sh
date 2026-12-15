#!/bin/bash
#SBATCH -A pi_ey239
#SBATCH --job-name=float32-omip-instantiate
#SBATCH --partition=gpu_h200
#SBATCH --gres=gpu:h200:1
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=logs/%x-%j.out

# Instantiate and precompile the environment on a GPU node, so that CUDA precompiles for the GPU the members
# run on. Submit from this directory, once, before `submit_members.sh`:
#
#   mkdir -p logs && sbatch instantiate.sh

export JULIA_NUM_PRECOMPILE_TASKS=8

julia --project -e 'using Pkg; Pkg.instantiate(); Pkg.precompile(); Pkg.status()'
julia --project -e 'using CUDA; CUDA.precompile_runtime(); CUDA.versioninfo()'
julia --project -e 'using ClimaOcean, SeawaterPolynomials; println("loaded")'
