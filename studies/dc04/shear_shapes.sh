#!/bin/sh
# Shapes with shear instead of the notched test at 45 degrees: FE, checks, fits, tables.
#     [JOBS=2] [THREADS=4] studies/dc04/shear_shapes.sh STAGE...    stages: fe fits cut images dic table
# Needs data/shapes with work/, and the `fe` stage of `hardening.sh` for the notched tests.
#     SHAPE=perforated-cross studies/dc04/shear_shapes.sh cut       # the best shape once more
#     ROUTE=dic1 GROUPS_="30+45+60" MODELS=yld studies/dc04/shear_shapes.sh fits
#     SHAPE=hourglass SEEDS="1 2 3" studies/dc04/shear_shapes.sh images dic   # seeds of the noise
# `images` needs the images of the notched tests, by `hardening.sh dic`. DIC with camera noise
# 1.64 0.154, about 0.02 pixels, goes to data/dc04_hardening/<truth>_noisy<seed>.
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
    images) out=data/dc04_hardening; options=$($py/shear_shapes.py camera "$SHAPE")
        for truth in ${TRUTHS:-full fixed}; do echo $truth "45-$SHAPE"; done | xargs -P "${JOBS:-2}" -L 1 sh -c "
            uv run --project scripts/dic scripts/dic/stereo_images.py --realistic --calculix $out/work/\$0-\$1 \
                --output $out/images/\$0-\$1 --threads ${THREADS:-4} $options > $out/work/images-\$0-\$1.log 2>&1" ;;
    dic) # A noise seed for each test: 100 times the repeat and the angle, 5 more for a shape.
        for seed in ${SEEDS:-1 2 3}; do for truth in ${TRUTHS:-full fixed}; do for test in 30 45 60 "45-$SHAPE"; do
            n=$((100 * seed + ${test%%-*})); [ "$test" = "${test%%-*}" ] || n=$((n + 5))
            echo $truth $test $seed $n; done; done; done |
            OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 xargs -P "${JOBS:-3}" -L 1 sh -c '
                d=data/dc04_hardening; to=$d/$0_noisy$2/$1; mkdir -p "$d/$0_noisy$2"
                more=; [ "$1" = "${1%%-*}" ] || more="--max-displacement 140 --leave-out 1.25"
                [ -e "$to/FGlob.csv" ] || uv run --project scripts/dic scripts/dic/stereo_correlate.py \
                    --images "$d/images/$0-$1" --output "$to" --noise 1.64 0.154 "$3" --vibration 0.02 \
                    --unloaded 3 "${to}_unloaded" --threads 3 $more > "$d/work/noisy$2-$0-$1.log" 2>&1' ;;
    table) $py/shear_shapes.py tests; $py/shear_shapes.py table "${ROUTE:-exact}" ;;
    *) sed -n '3p' "$0"; exit 1 ;;
    esac
done
