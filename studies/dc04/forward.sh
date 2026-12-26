#!/bin/sh
# The forward check of DC04, all stages: forward.sh [flat|control|real], about 2 to 3 hours on 28
# threads of a Ryzen 9 7950X. Needs what forward.py names.
set -eu
cd "$(dirname "$0")/../.."
fw() { uv run --project scripts/dic --with gmsh python -W ignore studies/dc04/forward.py "$@"; }
# Seven at a time, four threads each.
all() {
    printf '%s\n' "$@" | xargs -P 7 -I{} uv run --project scripts/dic --with gmsh \
        python -W ignore studies/dc04/forward.py run {} --threads 4
}
stage=${1:-all}
if [ "$stage" = flat ] || [ "$stage" = all ]; then
    fw flat dogbone:shell:1.4:0.45 dogbone:CPS8R:1.4:0.45 hill:shell:1.4:0.45 \
        hill:CPS8R:1.4:0.45 dogbone:shell:0.9:0.28 --threads 16
fi
if [ "$stage" = control ] || [ "$stage" = all ]; then
    fw cuts DN-45-3 --threads 28
    fw truth sim-dogbone --threads 14 &
    fw truth sim-notched --threads 14 &
    wait
    all sim-dogbone:dogbone:exact sim-dogbone:dogbone sim-dogbone:notched sim-dogbone:hill \
        sim-dogbone:identified sim-notched:notched sim-notched:dogbone
fi
if [ "$stage" = real ] || [ "$stage" = all ]; then
    fw cuts DN-45-4 --threads 28
    for t in DN-45-3 DN-45-4; do
        for s in dogbone notched second-limit second-free hill; do echo $t:$s; done
    done | xargs -P 7 -I{} uv run --project scripts/dic --with gmsh \
        python -W ignore studies/dc04/forward.py run {} --threads 4
fi
fw report
uv run --project scripts/dic --with gmsh --with matplotlib python -W ignore \
    studies/dc04/forward.py figure DN-45-3,DN-45-4
