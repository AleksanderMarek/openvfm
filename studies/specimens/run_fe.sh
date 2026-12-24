#!/bin/sh
# FE runs of the study of specimen shapes, several at a time, each angle on its own.
#
#     CCX=<ccx with umat_yld2000.f> [JOBS=6] [THREADS=2] studies/specimens/run_fe.sh OUTPUT PULL... [-- SHAPE...]
#
# Results in OUTPUT/<shape>, as `scripts/fe/hill_dn.sh` writes them. A run which has finished
# is not repeated, so the same command resumes after a stop. JOBS x THREADS cores are used.
set -eu
[ $# -ge 2 ] || { sed -n '2,8s/^# \{0,1\}//p' "$0"; exit 1; }
root=$(cd "$(dirname "$0")/../.." && pwd); output=$1; shift
pulls=
while [ $# -gt 0 ] && [ "$1" != -- ]; do pulls="$pulls $1"; shift; done
[ $# -eq 0 ] || shift
[ $# -gt 0 ] || set -- deep-notched-tall hourglass spline-notch d-specimen perforated-cross compliant
export MATERIAL=yld2000 root output THREADS="${THREADS:-2}"
for pull in $pulls; do for shape; do echo "$shape $pull"; done; done |
    xargs -P "${JOBS:-6}" -L 1 sh -c '
        out=$output/$0
        if grep -q "strain at the end" "$out/work/$1.log" 2>/dev/null; then
            echo "$0 $1: finished before"; exit 0
        fi
        mkdir -p "$out/work"
        if SHAPE=$0 PULLS=$1 "$root/scripts/fe/hill_dn.sh" "$out" "$out/work" "$THREADS" \
            > "$out/work/$1.queue" 2>&1; then
            echo "$(date +%T) $0 $1: $(grep CalculiX: "$out/work/$1.log")"
        else
            echo "$(date +%T) $0 $1: FAILED, see $out/work/$1.log"
        fi'
