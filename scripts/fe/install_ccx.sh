#!/bin/sh
# CalculiX 2.23 and gfortran from conda-forge, in a folder of their own.
#
#     install_ccx.sh [FOLDER]
#
# FOLDER defaults to $HOME/.local/share/vfm-fe. Needs Linux on x86-64, curl and about
# 1.5 GB. No root, no system packages, and no shell profile is changed. The program is
# FOLDER/envs/fe/bin/ccx; the last line printed sets CCX to it. If it is already there,
# nothing is changed.
set -eu
case "${1-}" in
    -h | --help) sed -n '2,9s/^# \{0,1\}//p' "$0"; exit 0 ;;
    -*) echo "unknown option $1, see --help" >&2; exit 1 ;;
esac
[ $# -le 1 ] || { echo "at most one argument, the folder" >&2; exit 1; }

version=2.10.0-1
# Of micromamba-linux-64 of that version, as in the .sha256 file released beside it.
checksum=73ffc9f5294c552c6abf3c647a014e3076a19e6dccd01286302e923a1cba9d1d
url=https://github.com/mamba-org/micromamba-releases/releases/download/$version/micromamba-linux-64

environment=$(cd "$(dirname "$0")" && pwd)/environment.yml
folder=${1:-$HOME/.local/share/vfm-fe}
case $folder in
    /*) ;;
    *) folder=$PWD/$folder ;;
esac
ccx=$folder/envs/fe/bin/ccx

# `ccx -v` ends with a failure status, so only its output is looked at.
works() {
    [ -x "$ccx" ] && "$ccx" -v 2>/dev/null | grep -q 'Version 2\.23'
}
finish() {
    printf 'export CCX="%s"\n' "$ccx"
}

if works; then
    echo "CalculiX 2.23 is already installed in $folder" >&2
    [ -x "$folder/envs/fe/bin/x86_64-conda-linux-gnu-gfortran" ] ||
        echo "without gfortran, which build_ccx.sh needs for UMATs" >&2
    finish
    exit 0
fi
if [ -e "$folder/envs/fe" ]; then
    echo "$folder/envs/fe exists but has no working CalculiX 2.23 (interrupted install?)." >&2
    echo "Remove that folder, or give another one, and run again." >&2
    exit 1
fi
if [ "$(uname -s) $(uname -m)" != "Linux x86_64" ]; then
    echo "this script is for Linux on x86-64" >&2
    exit 1
fi

mkdir -p "$folder"
micromamba=$folder/micromamba-linux-64
if [ -e "$micromamba" ]; then
    file=$micromamba
else
    file=$micromamba.part
    curl -fL -o "$file" "$url"
fi
if ! echo "$checksum  $file" | sha256sum -c --status -; then
    echo "SHA-256 of $file is not that of micromamba $version. Stopped." >&2
    echo "Remove the file to download it again." >&2
    exit 1
fi
chmod +x "$file"
[ "$file" = "$micromamba" ] || mv "$file" "$micromamba"

"$micromamba" create --yes --root-prefix "$folder" --no-rc --file "$environment"
works || { echo "installed, but $ccx does not run" >&2; exit 1; }
finish
