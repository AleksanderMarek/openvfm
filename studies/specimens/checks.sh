#!/bin/sh
# Checks on finished FE runs of the specimen shapes: force through five sections, whether the
# force still rises, and stress at the integration points. No fits.
#
#     studies/specimens/checks.sh OUTPUT PULL... [-- SHAPE...]
#
# OUTPUT is that of `run_fe.sh`. Makes OUTPUT/<shape>/<pull>_points, then runs
# `yld2000_fe -- check` on each shape, which also gives the residual at the truth.
set -eu
[ $# -ge 2 ] || { sed -n '2,8s/^# \{0,1\}//p' "$0"; exit 1; }
root=$(cd "$(dirname "$0")/../.." && pwd); output=$1; shift
pulls=
while [ $# -gt 0 ] && [ "$1" != -- ]; do pulls="$pulls $1"; shift; done
[ $# -eq 0 ] || shift
[ $# -gt 0 ] || set -- deep-notched-tall hourglass spline-notch d-specimen perforated-cross compliant
fe="uv run --project $root/scripts/fe"
for shape; do
    # Heights which avoid horizontal edges of holes.
    case $shape in
    deep-notched-tall) heights="-12.5 -5 0 5 12.5"; roi=27.9 ;;
    hourglass*) heights="-14 -6 4 9 14"; roi=30 ;;
    spline-notch) heights="-12 -4 0 4 12"; roi=30 ;;
    d-specimen) heights="-45 -20 0 20 45"; roi=100 ;;
    perforated-cross) heights="-13 -9 -3 5 12"; roi=28.7 ;;
    compliant) heights="-40 -20 0 20 40"; roi=84 ;;
    *) echo "no heights for $shape" >&2; exit 1 ;;
    esac
    out=$output/$shape
    printf '\n## %s\n\n' "$shape"
    for pull in $pulls; do
        [ -e "$out/${pull}_points/through/49.csv" ] ||
            $fe "$root/scripts/fe/integration_points.py" "$out/work/$pull" "$out/${pull}_points" --roi "$roi"
        # shellcheck disable=SC2086
        $fe "$root/scripts/fe/section_force.py" "$out/work/$pull" $heights | awk -v pull="$pull" '
            /at most/ { v = $(NF - 2) + 0; if (v > worst) worst = v }
            END { printf "%s: force through sections, largest error of all steps %.3f%%\n", pull, worst }'
        awk -v pull="$pull" '{ f[NR] = $1; if ($1 > top) { top = $1; at = NR } } END {
            printf "%s: %d steps, force in the last step %+.2f%%, largest at step %d\n",
                pull, NR, 100 * (f[NR] / f[NR - 1] - 1), at }' "$out/$pull/FGlob.csv"
        grep -h "strain at the end" "$out/work/$pull.log"
    done
    YLD2000_DN=$out cargo run -q --release --manifest-path "$root/Cargo.toml" --example yld2000_fe -- check
done
