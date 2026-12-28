#!/bin/sh
# All fits of the last part of studies/dc04/protocol.md, five at a time:
#     studies/dc04/yld2000.sh [LOG]
# Fits which are stored in target/dc04_yld2000 are kept: delete them to run them again.
# ONLY=REGEX picks fits. Needs data/dc04_dic, data/dc04_matchid and data/yld2000_dn.
set -e
cd "$(dirname "$0")/../.."
cargo build --release --example dc04_yld2000
log=${1:-target/dc04_yld2000.log}
export DC04_THREADS=${DC04_THREADS:-5}
real="all set1 set2 good 30+45 30+60 45+60 30 45 60"
all=DN-30-1+DN-30-2+DN-45-1+DN-45-3+DN-45-4+DN-60-1+DN-60-2
turned="$(echo $all | sed 's/DN-45-1/&!/') $(echo $all | sed 's/DN-45-3/&!/') $(echo $all | sed 's/DN-60-1/&!/;s/DN-60-2/&!/')"
sixty=$(echo $all | sed 's/DN-60-1/&!/;s/DN-60-2/&!/')
matchid="DN-30-1+DN-45-1+DN-45-3+DN-45-4+DN-60-1 DN-30-1+DN-45-3+DN-45-4+DN-60-1 DN-30-1+DN-45-1+DN-60-1"
list() {
    main="all set1 set2 good"
    for model in hill yld; do
        for fields in half total; do
            for group in $real; do echo "real $model $fields $group"; done
        done
        for group in $turned; do echo "real $model half $group"; done
        for group in $main $sixty; do echo "real $model frozen $group"; done
        for seed in 1 2 3; do
            for fields in half total frozen; do echo "sim$seed $model $fields 30+45+60"; done
            for group in 30+45 30+60 45+60 30 45 60; do echo "sim$seed $model total $group"; done
        done
        for set in keep matchid; do
            for group in $matchid; do echo "$set $model half $group"; done
            echo "$set $model frozen ${matchid%% *}"
        done
    done
    for group in $main; do
        echo "real yldlaw half $group"
        echo "real yldlaw frozen $group"
    done
}
list | grep -E "${ONLY:-.}" | while read -r set model fields group; do
    [ -f "target/dc04_yld2000/$set-$model-$fields-$group.csv" ] || echo "$set $model $fields $group"
done | xargs -P 5 -L 1 target/release/examples/dc04_yld2000 fit >> "$log" 2>&1

# The second solution of Yld2000-2D, which the eight starts miss: from a start near it, with the
# lower limit of the alphas removed, and at the limit of the protocol (protocol, change 5).
second=167.3,479.9,0.523,0.685,0.3,0.807,0.901,1.358,0.952,0.782
for lowest in -0.5 0.3; do
    for job in "real all" "real good" "real set1" "real set2" "sim1 30+45+60" "sim2 30+45+60" "sim3 30+45+60"; do
        echo "$lowest $job"
    done
done | DC04_START=$second xargs -P 5 -L 1 sh -c 'DC04_LOWEST=$0 target/release/examples/dc04_yld2000 cycle "$1" yld "$2" 0.5 > "target/dc04_yld2000/second$0-$1-$2.txt"'
