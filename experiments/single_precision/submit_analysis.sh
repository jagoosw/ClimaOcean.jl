#!/bin/bash
#SBATCH -A prio_ey239
#SBATCH --job-name=float32-omip-analysis
#SBATCH --partition=priority
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=9
#SBATCH --mem=96G
#SBATCH --output=logs/%x-%j.out

# The Float32 members against the Float64 ensemble, then the plot of every annual series. Submit from this
# directory:
#
#   sbatch submit_analysis.sh                      # years 28 to 47, every fourth record of the 3D output
#   FIRST=18 LAST=38 sbatch submit_analysis.sh     # another window
#   STRIDE=0 sbatch submit_analysis.sh             # without the transports: minutes, not hours

export NUMERICALEARTH_DATA_DIRECTORY=$(pwd)/data
export SINGLE_PRECISION_OUTPUT=${SINGLE_PRECISION_OUTPUT:-/nfs/roberts/pi/pi_ey239/js5256/output/float32_omip}

module purge
module load Julia

julia --project --threads=9 analyse_members.jl ${FIRST:-28} ${LAST:-47} ${STRIDE:-4} || exit 1

# The plot has an environment of its own, with nothing of the model in it
julia --project=plotting -e 'using Pkg; Pkg.instantiate()'
julia --project=plotting plotting/plot_members.jl
