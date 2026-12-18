#!/bin/bash
#SBATCH -A prio_ey239
#SBATCH --job-name=float32-omip-pair
#SBATCH --partition=priority_gpu
#SBATCH --gpus=h200:1
#SBATCH --time=5:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=16G
#SBATCH --exclude=a1127u05n01
#SBATCH --output=logs/%x-%j.out
#SBATCH --mail-type=END,FAIL

# A short Float64 and treated Float32 pair in one job, so that a change to the stack waits in the queue once: the
# environment in ./residual_fix is moved to the tips of the branches it follows and precompiled, then the two
# unperturbed members run one after the other from scratch. Submit from this directory:
#
#   SINGLE_PRECISION_OUTPUT=<new directory> sbatch submit_pair.sh              # two years each
#   YEARS=5 SINGLE_PRECISION_OUTPUT=<new directory> sbatch --time=10:00:00 submit_pair.sh

set -uo pipefail

[ -d data/JRA55 ] || { echo "no ./data: run 'bash link_data.sh' first"; exit 1; }
[ -n "${SINGLE_PRECISION_OUTPUT:-}" ] || { echo "set SINGLE_PRECISION_OUTPUT to a new directory"; exit 1; }
export NUMERICALEARTH_DATA_DIRECTORY=$(pwd)/data
export SINGLE_PRECISION_FORCING=$NUMERICALEARTH_DATA_DIRECTORY/JRA55
export JULIA_NUM_PRECOMPILE_TASKS=8

environment=${MEMBER_ENVIRONMENT:-residual_fix}

module purge
module load Julia

nvidia-smi --query-gpu=name,driver_version --format=csv

julia --project=$environment -e 'using Pkg; Pkg.update(); Pkg.precompile(); Pkg.status(["Oceananigans", "NumericalEarth", "ClimaSeaIce", "SeawaterPolynomials"])' || exit 1

for member in "Float64 standard 0" "Float32 treated 0"; do
    echo "######## $member for ${YEARS:-2} years, output in $SINGLE_PRECISION_OUTPUT"
    julia --project=$environment --threads=4 --gcthreads=4,1 single_precision_member.jl $member ${YEARS:-2} || echo "######## FAILED: $member"
done
