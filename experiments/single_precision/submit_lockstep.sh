#!/bin/bash
#SBATCH -A prio_ey239
#SBATCH --job-name=float32-lockstep
#SBATCH --partition=priority_gpu
#SBATCH --gpus=h200:1
#SBATCH --time=3:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=20G
#SBATCH --exclude=a1127u05n01
#SBATCH --output=logs/%x-%j.out

# Two variants of the one-degree OMIP member stepped side by side (see lockstep_members.jl):
#
#   MEMBER_ENVIRONMENT=isopycnal_fix sbatch submit_lockstep.sh standard treated          # 480 steps, 30 days
#   MEMBER_ENVIRONMENT=isopycnal_fix sbatch submit_lockstep.sh standard recentered 160

[ -d data/JRA55 ] || { echo "no ./data: run 'bash link_data.sh' first"; exit 1; }
export NUMERICALEARTH_DATA_DIRECTORY=$(pwd)/data
export SINGLE_PRECISION_FORCING=$NUMERICALEARTH_DATA_DIRECTORY/JRA55
export SINGLE_PRECISION_OUTPUT=${SINGLE_PRECISION_OUTPUT:-/nfs/roberts/pi/pi_ey239/js5256/output/float32_omip_lockstep}

module purge
module load Julia

echo "lockstep $@ on $(hostname), output in $SINGLE_PRECISION_OUTPUT"

julia --project=${MEMBER_ENVIRONMENT:-.} --threads=4 --gcthreads=4,1 lockstep_members.jl "$@"
