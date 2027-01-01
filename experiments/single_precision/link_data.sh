#!/bin/bash
# Link the input data already on Bouchet into ./data, laid out as NumericalEarth's data directory, so that nothing
# is downloaded. Fails if a file is missing. Run once from this directory, on a login node:
#
#   bash link_data.sh
#
# Files are linked one by one, so the caches NumericalEarth writes beside them stay in ./data.

set -euo pipefail

OAEMIP_DATA=${OAEMIP_DATA:-/nfs/roberts/pi/pi_ey239/js5256/OAEMIP/data}
climatology=$OAEMIP_DATA/climatology
data=$(pwd)/data

link() { # link <source file> <directory under ./data>
    [ -f "$1" ] || { echo "MISSING: $1"; exit 1; }
    mkdir -p "$data/$2"
    ln -sfn "$1" "$data/$2/$(basename "$1")"
}

for variable in friver huss licalvf prra prsn psl rlds rsds tas uas vas; do
    link $OAEMIP_DATA/forcing_data/RYF.$variable.1990_1991.nc JRA55
done

# JRA55-do from 1958 to 2018, for SINGLE_PRECISION_FORCING_DATASET=multi_year
for year in $(seq 1958 2018); do
    for file in $OAEMIP_DATA/forcing_data/*_input4MIPs_atmosphericState_OMIP_MRI-JRA55-do-1-5-0_gr_${year}0101*.nc; do
        link $file JRA55
    done
done

link $OAEMIP_DATA/caches/ORCA/eORCA1.2_mesh_mask.nc ORCA
link $OAEMIP_DATA/caches/ORCA/eORCA_R1_bathy_meter_v2.2.nc ORCA

link $climatology/woa_t_annual.nc WOA/annual
link $climatology/woa_s_annual.nc WOA/annual
link $climatology/SIheff_1993_01.nc ECCO/v4
link $climatology/SIarea_1993_01.nc ECCO/v4

for month in 01 02 03 04 05 06 07 08 09 10 11 12; do
    link $climatology/woa_s_monthly_$month.nc WOA/monthly
    link $climatology/SeaWiFS_chlorophyll_1deg_2000-$month.nc SeaWiFS
done

echo "linked $(find "$data" -type l | wc -l) files into $data"
