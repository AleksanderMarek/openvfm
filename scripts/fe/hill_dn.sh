#!/bin/sh
# The deep-notched specimen of the 2020 paper in Hill48, pulled at 0, 30, 45, 60 and 90
# degrees to the rolling direction, in parallel.
#
#     CCX=<ccx with umat_hill.f> scripts/fe/hill_dn.sh OUTPUT WORK [THREADS each]
#
# OUTPUT/<pull> gets displacements and force, OUTPUT/<pull>_exact exact strain, F and stress.
# WORK keeps the files of CalculiX. The material is the published fit of DN-45-3.
# SIZES="1.0 0.3" sets the elements far from and at the notches, PULLS the angles.
set -eu
[ $# -ge 2 ] || { sed -n '2,10s/^# \{0,1\}//p' "$0"; exit 1; }
here=$(dirname "$0"); output=$1; work=$2; threads=${3:-3}
set -- ${SIZES:-1.0 0.3}
size=$1; at_cuts=$2
mkdir -p "$work"
jobs=
for pull in ${PULLS:-0 30 45 60 90}; do
    uv run --project "$here" "$here/specimen.py" --shape deep-notched --clamped \
        --hardening ludwik --e 200000 --nu 0.3 --y0 174.3 --k 504.4 --n 0.51 \
        --hill 176.7,190.5,106.3 --angle $((90 - pull)) \
        --size "$size" --size-at-cuts "$at_cuts" --pull 1.5 --ramp 1.5 --steps 50 --pitch 0.14 \
        --threads "$threads" --output "$output/$pull" --exact "$output/${pull}_exact" \
        --work "$work/$pull" > "$work/$pull.log" 2>&1 &
    jobs="$jobs $!"
done
failed=0
for job in $jobs; do wait "$job" || failed=1; done
tail -n 3 "$work"/*.log
exit $failed
