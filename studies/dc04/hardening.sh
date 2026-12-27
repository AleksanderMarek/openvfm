#!/bin/sh
# Differential hardening: truths, FE, checks, fits, stereo DIC and forward runs, 28 threads.
#     studies/dc04/hardening.sh [STAGE...]    stages: fe exact dic measured forward table
# Needs data/dc04/reference, data/yld2000_dn with work/, and CalculiX with umat_evolving.f:
#     S=$HOME/.local/share/vfm-fe; cp -r $S/umat_yld2000 $S/umat_evolving
#     scripts/fe/build_ccx.sh $S/envs/fe scripts/fe/umat_evolving.f $S/umat_evolving
# Fits go to target/dc04_yld2000/dc04_hardening_<truth>_exact-... and ..._dic1-...
set -e
cd "$(dirname "$0")/../.."
export CCX=${CCX_EVOLVING:-$HOME/.local/share/vfm-fe/umat_evolving/ccx}
program="uv run --project scripts/fe python studies/dc04/hardening.py"
out=data/dc04_hardening
fits() { # folder suffix, truths
    export DC04_THREADS=4
    for truth in $2; do
        for model in yld bulge yldlaw bulgelaw hill; do echo "dc04_hardening/${truth}_$1 $model"; done
    done | xargs -P 7 -L 1 sh -c 'target/release/examples/dc04_yld2000 fit $0 $1 half 30+45+60'
}
for stage in ${*:-fe exact dic measured forward table}; do
    case $stage in
    fe)
        mkdir -p $out/work
        $program truths
        for truth in fixed biaxial full; do for pull in 30 45 60; do echo $truth $pull; done; done |
            xargs -P 9 -L 1 sh -c "$program run \$0 \$1 --threads 3 > $out/work/\$0-\$1.log 2>&1"
        for truth in fixed biaxial full; do for pull in 30 45 60; do $program check $truth $pull; done; done
        ;;
    exact)
        cargo build --release --example dc04_yld2000
        fits exact "fixed biaxial full" ;;
    dic) # as data/yld2000_dn/dic1; `fixed` is made anew from its own FE run
        for truth in ${TRUTHS:-fixed biaxial full}; do for pull in 30 45 60; do echo $truth $pull; done; done |
            xargs -P 9 -L 1 sh -c 'd=data/dc04_hardening; run="uv run --project scripts/dic scripts/dic"
                $run/stereo_images.py --realistic --calculix $d/work/$0-$1 --roi 17.6 --margin 100 \
                    --output $d/images/$0-$1 > $d/work/images-$0-$1.log 2>&1 &&
                $run/stereo_correlate.py --images $d/images/$0-$1 --output $d/$0_dic1/$1 \
                    --noise 0.41 0.0385 1 --vibration 0.02 > $d/work/dic1-$0-$1.log 2>&1' ;;
    measured) fits dic1 "${TRUTHS:-fixed biaxial full}" ;;
    forward)
        for set in full fixed yld bulgelaw; do echo $set; done |
            xargs -P 4 -I '{}' $program forward '{}' 45 --threads 7 ;;
    table) $program table ;;
    *) sed -n '3p' "$0"; exit 1 ;;
    esac
done
