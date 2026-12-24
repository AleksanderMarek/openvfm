#!/bin/sh
# The deep-notched specimen of the 2020 paper in Hill48 or Yld2000-2D, pulled at 0, 30, 45,
# 60 and 90 degrees to the rolling direction, in parallel.
#
#     CCX=<ccx with umat_hill.f> scripts/fe/hill_dn.sh OUTPUT WORK [THREADS each]
#     MATERIAL=yld2000 CCX=<ccx with umat_yld2000.f> scripts/fe/hill_dn.sh OUTPUT WORK [THREADS]
#
# OUTPUT/<pull> gets displacements and force, OUTPUT/<pull>_exact exact strain, F and stress.
# WORK keeps the files of CalculiX. MATERIAL hill, the default, is the published fit of
# DN-45-3; yld2000 is the reference of the paper from dogbone and bulge tests (Table 4, 10 MPa).
# SIZES="1.0 0.3" sets the elements far from and at the notches, PULLS the angles.
set -eu
[ $# -ge 2 ] || { sed -n '2,13s/^# \{0,1\}//p' "$0"; exit 1; }
here=$(dirname "$0"); output=$1; work=$2; threads=${3:-3}
case ${MATERIAL:-hill} in
hill) material="--y0 174.3 --k 504.4 --n 0.51 --hill 176.7,190.5,106.3" ;;
yld2000) material="--y0 164 --k 459 --n 0.43 --yld2000 1.071,1.000,0.774,0.899,0.923,0.880,0.975,1.010" ;;
*) echo "MATERIAL is hill or yld2000" >&2; exit 1 ;;
esac
set -- ${SIZES:-1.0 0.3}
size=$1; at_cuts=$2
mkdir -p "$work"
jobs=
for pull in ${PULLS:-0 30 45 60 90}; do
    uv run --project "$here" "$here/specimen.py" --shape deep-notched --clamped \
        --hardening ludwik --e 200000 --nu 0.3 $material --angle $((90 - pull)) \
        --size "$size" --size-at-cuts "$at_cuts" --pull 1.5 --ramp 1.5 --steps 50 --pitch 0.14 \
        --threads "$threads" --output "$output/$pull" --exact "$output/${pull}_exact" \
        --work "$work/$pull" > "$work/$pull.log" 2>&1 &
    jobs="$jobs $!"
done
failed=0
for job in $jobs; do wait "$job" || failed=1; done
tail -n 3 "$work"/*.log
exit $failed
