#!/bin/sh
# CalculiX 2.23 with an Abaqus UMAT linked in.
#
#     build_ccx.sh ENVIRONMENT UMAT.f FOLDER
#
# ENVIRONMENT is the conda environment of environment.yml, UMAT.f holds `subroutine umat`
# with the Abaqus arguments. The program is FOLDER/ccx. The first build compiles all of
# CalculiX in FOLDER; later ones only the UMAT. Name the material ABAQUSNL<NAME> in the
# input: the UMAT then gets logarithmic strain and Cauchy stress without rotation.
set -eu
[ $# = 3 ] || { sed -n '2,10s/^# \{0,1\}//p' "$0"; exit 1; }
env=$(realpath "$1"); umat=$(realpath "$2"); mkdir -p "$3"; folder=$(realpath "$3")
cc=$env/bin/x86_64-conda-linux-gnu-gcc
fc=$env/bin/x86_64-conda-linux-gnu-gfortran
archive=$folder/ccx_2.23.src.tar.bz2
src=$folder/CalculiX/ccx_2.23/src
if [ ! -d "$src" ]; then
    curl -fsSL -o "$archive" https://www.dhondt.de/ccx_2.23.src.tar.bz2
    # Of the file as downloaded in December 2026; the site publishes no checksum.
    echo "9c88385c10fb04f5dc6c4e98027a51bebdd8aee3920e05190d6c1dd08357d6e7  $archive" | sha256sum -c -
    tar xjf "$archive" -C "$folder"
fi
cd "$src"
# umat_abaqusnl.f of 2.23 turns the stress at the start of an increment with the stretch
# u0, which it never sets, so a UMAT which updates that stress gets a wrong one.
if ! grep -q 'u0(1,1)=' umat_abaqusnl.f; then
    awk '
        /calculation of the local rotation tensor at the start/ && !done {
            split("1,1 2,2 3,3 1,2 1,3 2,3", at, " ")
            for (i = 1; i <= 6; i++) {
                printf "      u0(%s)=xm1(%d)/wum1(1)+xm2(%d)/wum1(2)\n", at[i], i, i
                printf "     &     +xm3(%d)/wum1(3)\n", i
            }
            print "      u0(2,1)=u0(1,2)\n      u0(3,1)=u0(1,3)\n      u0(3,2)=u0(2,3)"
            done = 1
        }
        { print }' umat_abaqusnl.f > patched.f
    grep -q 'u0(1,1)=' patched.f
    mv patched.f umat_abaqusnl.f
fi
cat > Makefile.vfm <<EOF
CFLAGS = -w -O2 -fopenmp -std=gnu17 -fpermissive -I $env/include/spooles -I $env/include -DARCH="Linux" -DSPOOLES -DARPACK -DMATRIXSTORAGE -DUSE_MT=1
FFLAGS = -w -O2 -fopenmp -fallow-argument-mismatch -cpp
.c.o:
	$cc \$(CFLAGS) -c \$<
.f.o:
	$fc \$(FFLAGS) -c \$<
include Makefile.inc
OBJECTS = \$(patsubst umat.o,,\$(SCCXF:.f=.o)) \$(SCCXC:.c=.o) ccx_2.23.o
ccx.a: \$(OBJECTS)
	rm -f \$@; ar cr \$@ \$(OBJECTS)
EOF
make -s -j "${JOBS:-4}" -f Makefile.vfm ccx.a
"$fc" -O2 -c "$umat" -o vfm_umat.o
"$fc" -fopenmp -o "$folder/ccx" ccx_2.23.o vfm_umat.o ccx.a "$env/lib/spoolesMT.a" "$env/lib/spooles.a" \
    -L"$env/lib" -Wl,-rpath,"$env/lib" -larpack -llapack -lblas -lpthread -lm
echo "$folder/ccx"
