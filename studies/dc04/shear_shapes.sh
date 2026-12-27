#!/bin/sh
# Shapes with shear instead of the notched test at 45 degrees: FE, checks, fits, tables.
#     [JOBS=2] [THREADS=4] studies/dc04/shear_shapes.sh STAGE...    stages: fe fits cut table
# Needs data/shapes with work/, and the `fe` stage of `hardening.sh` for the notched tests.
#     SHAPE=perforated-cross studies/dc04/shear_shapes.sh cut       # the best shape once more
#     ROUTE=dic1 GROUPS_="30+45+60" MODELS=yld studies/dc04/shear_shapes.sh fits
# A fit which exists is not made again.
set -e
cd "$(dirname "$0")/../.."
export CCX=${CCX_EVOLVING:-$HOME/.local/share/vfm-fe/umat_evolving/ccx} DC04_THREADS=${THREADS:-4}
py="uv run --project scripts/fe --with matplotlib python studies/dc04"
cross=45-perforated-cross d=45-d-specimen glass=45-hourglass
fits() { # route, sets...
    route=$1; shift
    for model in ${MODELS:-yld bulge bulgelaw}; do for truth in ${TRUTHS:-full fixed}; do
        for set; do echo "$truth $route $model $set"; done; done; done |
        xargs -P "${JOBS:-2}" -L 1 sh -c '
            [ -e "target/dc04_yld2000/dc04_hardening_$0_$1-$2-half-$3.csv" ] ||
                target/release/examples/dc04_yld2000 fit "dc04_hardening/$0${1:+_$1}" "$2" half "$3"'
}
for stage; do
    case $stage in
    fe) for test in $cross $d $glass; do for truth in full fixed; do echo $truth $test; done; done |
            xargs -P 6 -L 1 sh -c "$py/hardening.py run \$0 \$1 --threads 1"
        for test in $cross $d $glass; do for truth in full fixed; do $py/hardening.py check $truth $test; done; done ;;
    fits) cargo build -q --release --example dc04_yld2000
        fits "${ROUTE:-exact}" ${GROUPS_:-30+45+60 30+60 30+60+$cross 30+60+$d 30+60+$glass 45 $cross $d $glass} ;;
    cut) $py/shear_shapes.py cut "45-$SHAPE"
        fits exact "30+60+45-$SHAPE-cut" "45-$SHAPE-cut" ;;
    table) $py/shear_shapes.py tests; $py/shear_shapes.py table "${ROUTE:-exact}" ;;
    *) sed -n '3p' "$0"; exit 1 ;;
    esac
done
