#!/bin/sh
# Noise and fits of the study of specimen shapes, several at a time.
#
#     [JOBS=4] [THREADS=4] studies/specimens/fits.sh noise|exact|linear|noisy|rows|pairs|quadratic OUTPUT [SHAPE...]
#
# OUTPUT is that of `run_fe.sh`. noise makes OUTPUT/<shape>_noise1 to 3 with a seed for each
# pull, 100 x repeat + pull. The others fit Yld2000-2D: exact F, exact displacements, noisy
# displacements, all with 8 rows removed at each loaded end; the same without removed rows
# (rows); deep-notched at 45 degrees with a second test (pairs, exact and noisy); quadratics
# near edges instead of the default fit, 30+45+60 only (quadratic). Tables go to
# OUTPUT/fits, one file for each fit, and `tables.py` reads them. A fit whose file exists is
# not repeated.
set -eu
[ $# -ge 2 ] || { sed -n '2,13s/^# \{0,1\}//p' "$0"; exit 1; }
root=$(cd "$(dirname "$0")/../.." && pwd); what=$1; output=$(cd "$2" && pwd); shift 2
[ $# -gt 0 ] || set -- deep-notched-tall hourglass spline-notch d-specimen perforated-cross compliant
base=deep-notched-tall
if [ "$what" = noise ]; then
    for repeat in 1 2 3; do for shape; do
        pulls="30 45 60"; [ "$shape" != $base ] || pulls="$pulls 90"
        for pull in $pulls; do
            [ -e "$output/${shape}_noise$repeat/$pull/Uy/49.csv" ] ||
                echo "--input $output/$shape/$pull --output $output/${shape}_noise$repeat/$pull --seed $((100 * repeat + pull))"
        done
    done; done | xargs -r -P "${JOBS:-4}" -L 1 uv run --project "$root/scripts/fe" \
        "$root/scripts/fe/noise.py" --step 9 --mm-per-pixel grid
    exit
fi
(cd "$root" && cargo build -q --release --example yld2000_fe)
mkdir -p "$output/fits"
fits() { # folder, route, ends, groups
    folder=$1; route=$2; ends=$3; shift 3
    for group; do echo "$folder $route $ends $group"; done
}
case $what in
exact | linear) for shape; do fits "$shape" "$what" 8 45 30+45+60; done ;;
noisy) for r in 1 2 3; do for shape; do fits "${shape}_noise$r" linear 8 45 30+45+60; done; done ;;
rows) for shape; do
    fits "$shape" exact 0 45 30+45+60; fits "$shape" linear 0 45 30+45+60
    for r in 1 2 3; do fits "${shape}_noise$r" linear 0 45 30+45+60; done
done ;;
quadratic) for shape; do fits "$shape" quadratic 8 30+45+60; done
    for r in 1 2 3; do for shape; do fits "${shape}_noise$r" quadratic 8 30+45+60; done; done ;;
pairs) for route in exact linear; do for shape; do
    second=$shape:45; [ "$shape" != $base ] || second=90
    fits $base $route 8 "45+$second"
done; done
    for r in 1 2 3; do for shape; do
        second=${shape}_noise$r:45; [ "$shape" != $base ] || second=90
        fits ${base}_noise$r linear 8 "45+$second"
    done; done ;;
*) echo "unknown: $what" >&2; exit 1 ;;
esac | root=$root output=$output RAYON_NUM_THREADS=${THREADS:-4} xargs -P "${JOBS:-4}" -L 1 sh -c '
    file=$output/fits/$0-$1-ends$2-$3.md
    [ ! -e "$file" ] || exit 0
    program=$root/target/release/examples/yld2000_fe
    export YLD2000_DN=$output/$0
    if { "$program" control "$1" "ends=$2" "$3" && "$program" regions yld2000 "$1" "ends=$2" "$3"; } \
        > "$file.part" 2> "${file%.md}.err"; then
        mv "$file.part" "$file"; echo "$(date +%T) $(head -n 1 "${file%.md}.err")  ($0, $1, ends $2)"
    else
        echo "$(date +%T) FAILED: $0 $1 $2 $3, see ${file%.md}.err"
    fi'
