#!/bin/bash
#SBATCH -A pi_ey239
#SBATCH --job-name=float32-omip
#SBATCH --partition=gpu_h200
#SBATCH --gres=gpu:h200:1
#SBATCH --time=2-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --array=0-8
#SBATCH --output=logs/%x-%A-%a.out

# The nine members of the experiment: five Float64, three treated Float32, one standard Float32. Submit from
# this directory, again after a time limit to continue every member from its latest checkpoint:
#
#   mkdir -p logs && sbatch submit_members.sh            # 50 years
#   YEARS=1 sbatch --array=0,5 submit_members.sh         # a one-year pair
#
members=("Float64 standard 0" "Float64 standard 1" "Float64 standard 2" "Float64 standard 3" "Float64 standard 4"
         "Float32 treated 0" "Float32 treated 1" "Float32 treated 2"
         "Float32 standard 0")

export SINGLE_PRECISION_FORCING=${SINGLE_PRECISION_FORCING:-/nfs/roberts/pi/pi_ey239/js5256/OAEMIP/data/forcing_data}
export SINGLE_PRECISION_OUTPUT=${SINGLE_PRECISION_OUTPUT:-/nfs/roberts/pi/pi_ey239/js5256/output/float32_omip}

julia --project --threads=8 single_precision_member.jl ${members[$SLURM_ARRAY_TASK_ID]} ${YEARS:-50}
