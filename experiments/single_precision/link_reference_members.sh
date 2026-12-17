#!/bin/bash
# Link the standard Float64 members of one output directory into another, so that a short test run can be
# analysed against them without copying:
#
#   bash link_reference_members.sh <directory with the 50-year members> <directory of the test run>

set -euo pipefail

source=$1
target=$2

mkdir -p $target

for member in $source/float64_standard_*; do
    ln -sfn $member $target/$(basename $member)
    echo "linked $(basename $member)"
done
