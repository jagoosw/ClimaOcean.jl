#!/bin/bash
#SBATCH -A prio_ey239
#SBATCH --job-name=float32-omip
#SBATCH --partition=priority_gpu
#SBATCH --gpus=h200:1
#SBATCH --time=3-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=16G
#SBATCH --exclude=a1127u05n01
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --mail-type=END,FAIL
#SBATCH --array=0-8

# The nine members of the experiment: five Float64, three treated Float32, one standard Float32, and a tenth for
# reference: one treated Float64. Submit from
# this directory, after `bash link_data.sh` and `sbatch instantiate.sh`. Each task carries on from the latest
# checkpoint of its member, so submit again after a time limit:
#
#   sbatch submit_members.sh                             # 50 years
#   YEARS=1 sbatch --array=0,5 --time=6:00:00 submit_members.sh   # a one-year Float64 and treated Float32 pair
#   sbatch --array=9 --mem-per-cpu=20G submit_members.sh           # the treated Float64 member, outside the default array
#   sbatch --array=10 --mem-per-cpu=20G submit_members.sh          # Float64 with the re-centered equation of state alone
#   sbatch --array=11 --mem-per-cpu=20G submit_members.sh          # that with the expansion coefficients of TEOS-10
#   sbatch --array=12,13 --mem-per-cpu=20G submit_members.sh       # treated Float32 with those coefficients
#   MEMBER_ENVIRONMENT=sea_ice_fix sbatch --array=14-16 --mem-per-cpu=20G submit_members.sh   # and compensated sea ice
#   sbatch --array=17-23 --mem-per-cpu=20G submit_members.sh       # seven more standard Float64 members
#   MEMBER_ENVIRONMENT=sea_ice_fix sbatch --array=24-26 --mem-per-cpu=20G submit_members.sh   # treated Float32 with compensated sea ice
#
# MEMBER_SPEC="<float type> <treatment>" takes the member number from the array index in place of the list below,
# for any number of seeds. The one-year pairs, two of each at a time:
#
#   MEMBER_SPEC="Float64 standard" YEARS=1 sbatch --array=1-20%2 --mem-per-cpu=20G submit_members.sh
#   MEMBER_SPEC="Float32 treated_ice_tabulated" MEMBER_ENVIRONMENT=sea_ice_fix YEARS=1 sbatch --array=1-20%2 --mem-per-cpu=20G submit_members.sh
#   MEMBER_SPEC="Float32 treated_ice_tabulated" MEMBER_ENVIRONMENT=kelvin_fix YEARS=1 sbatch --array=1-5 …   # with the kelvin conversion fixed
#   MEMBER_SPEC="Float64 standard_ice" MEMBER_ENVIRONMENT=sea_ice_fix YEARS=1 sbatch --array=1-5 …            # Float64 with compensated sea ice
#
# MEMBER_ENVIRONMENT=residual_fix runs a member in the environment of that directory, which follows the tip of the
# Oceananigans branch, where the one of this directory stays at the commit the 50-year members ran with.
#
# The treated Float64 member has the re-centered equation of state and the compensated sums in double precision,
# which separates what the treatment changes from what single precision does. The memory of a member grows to
# about 134G over 50 years, past the 128G asked for here, hence the larger request.

members=("Float64 standard 0" "Float64 standard 1" "Float64 standard 2" "Float64 standard 3" "Float64 standard 4"
         "Float32 treated 0" "Float32 treated 1" "Float32 treated 2"
         "Float32 standard 0"
         "Float64 treated 0"
         "Float64 recentered 0"
         "Float64 recentered_tabulated 0"
         "Float32 treated_tabulated 0" "Float32 treated_tabulated 1"
         "Float32 treated_ice_tabulated 0" "Float32 treated_ice_tabulated 1" "Float32 treated_ice_tabulated 2"
         "Float64 standard 5" "Float64 standard 6" "Float64 standard 7"
         "Float64 standard 8" "Float64 standard 9" "Float64 standard 10" "Float64 standard 11"
         "Float32 treated_ice 0" "Float32 treated_ice 1" "Float32 treated_ice 2")

IDX=${SLURM_ARRAY_TASK_ID:-0}
member=${MEMBER_SPEC:+$MEMBER_SPEC $IDX}
member=${member:-${members[$IDX]}}

# Every input is read from ./data, which `link_data.sh` fills with links to the data already on Bouchet
[ -d data/JRA55 ] || { echo "no ./data: run 'bash link_data.sh' first"; exit 1; }
export NUMERICALEARTH_DATA_DIRECTORY=$(pwd)/data
export SINGLE_PRECISION_FORCING=$NUMERICALEARTH_DATA_DIRECTORY/JRA55
export SINGLE_PRECISION_OUTPUT=${SINGLE_PRECISION_OUTPUT:-/nfs/roberts/pi/pi_ey239/js5256/output/float32_omip}

module purge
module load Julia

echo "[$IDX] $member for ${YEARS:-50} years on $(hostname), output in $SINGLE_PRECISION_OUTPUT"
nvidia-smi --query-gpu=name,driver_version --format=csv

julia --project=${MEMBER_ENVIRONMENT:-.} --threads=4 --gcthreads=4,1 single_precision_member.jl $member ${YEARS:-50}
