#!/bin/bash
# Link the members of one output directory into another, so that a short test of one member can be analysed
# against them without copying:
#
#   bash link_reference_members.sh <directory with the 50-year members> <directory of the test run> <member tested>
#
# The member tested, such as float32_treated_0, is never linked: the test writes its own.

set -euo pipefail

source=$1
target=$2
tested=$3

mkdir -p $target

for member in $source/float64_* $source/float32_*; do
    name=$(basename $member)
    [ $name = $tested ] && continue
    [ -e $target/$name ] && [ ! -L $target/$name ] && { echo "kept $name, which the test wrote"; continue; }
    ln -sfn $member $target/$name
    echo "linked $name"
done
