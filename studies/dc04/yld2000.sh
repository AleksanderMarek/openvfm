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
matchid="DN-30-1+DN-45-1+DN-45-3+DN-45-4+DN-60-1 DN-30-1+DN-45-3+DN-45-4+DN-60-1 DN-30-1+DN-45-1+DN-60-1"
for fields in half frozen total; do
    for model in hill yld yldlaw; do
        for group in $real $turned; do echo "real $model $fields $group"; done
        for seed in 1 2 3; do
            groups="30+45+60 30+45 30+60 45+60 30 45 60"
            # `half` only repeats `total` where that converges (protocol, change 4).
            [ $fields = half ] && groups=30+45+60
            for group in $groups; do echo "sim$seed $model $fields $group"; done
        done
        for set in keep matchid; do
            for group in $matchid; do echo "$set $model $fields $group"; done
        done
    done
done | grep -E "${ONLY:-.}" | while read -r set model fields group; do
    [ -f "target/dc04_yld2000/$set-$model-$fields-$group.csv" ] || echo "$set $model $fields $group"
done | xargs -P 5 -L 1 target/release/examples/dc04_yld2000 fit >> "$log" 2>&1
