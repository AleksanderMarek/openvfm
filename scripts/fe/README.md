# Test data from CalculiX

Specimen geometry and material in, a dataset folder out: displacements on a DIC grid and the force, optionally with exact strain, deformation gradient and stress. The material is von Mises with linear hardening, or, from Python, a Fortran UMAT. Every script explains its options with `--help`.

```sh
export CCX=<path to ccx>
uv run --project scripts/fe scripts/fe/specimen.py --shape hole-notches \
    --output data/fe_hole_notches --exact data/fe_hole_notches_exact \
    --size 0.7 --size-at-cuts 0.25 --pull 0.4 --ramp 1.5 --threads 6
uv run --project scripts/fe scripts/fe/noise.py \
    --input data/fe_hole_notches --output data/fe_hole_notches_noise1 --seed 1
cargo run --release -- fe_hole_notches --method linear --smoothing 2.6
```

- `specimen.py`: the pipeline. A shape is a rectangular sheet less ellipses, which are holes, or notches where they cross the edge: `--cut X,Y,R` or `X,Y,RX,RY,ANGLE`, repeated. `--work` keeps the files of CalculiX, `--reuse` exports them again on another grid.
  `--points NX,NY`, `--centroids`, `--small-strain` and `--clamped` are for the test of the 2017 paper (`--shape paper-2017`, command in `docs/perf-log.md`).
- `noise.py`: noise of DIC on exact displacements, with the correlation of overlapping subsets.
- `compare_abaqus.py`: runs an Abaqus mesh in CalculiX and compares displacements and force at every load step.
- `fe.py`, `mesh.py`: the parts, to use from Python. `solve` also takes a `UserMaterial`.
- `test_fe.py`: `uv run --project scripts/fe --with pytest pytest scripts/fe`.

## Installing CalculiX

No system packages or root needed. CalculiX 2.23 and gfortran come from conda-forge through [micromamba](https://github.com/mamba-org/micromamba-releases/releases), a single file (version 2.10.0-1 was used). Compare its SHA-256 with the `.sha256` file beside it; micromamba checks the packages itself.

```sh
curl -fLO https://github.com/mamba-org/micromamba-releases/releases/download/2.10.0-1/micromamba-linux-64
curl -fL https://github.com/mamba-org/micromamba-releases/releases/download/2.10.0-1/micromamba-linux-64.sha256
sha256sum micromamba-linux-64    # must equal the line above
chmod +x micromamba-linux-64
./micromamba-linux-64 create --root-prefix <folder> --no-rc --file scripts/fe/environment.yml
export CCX=<folder>/envs/fe/bin/ccx
```

That takes about 1.5 GB. For CalculiX without the compilers, `calculix=2.23` alone is enough.

## Fortran UMATs

The packaged CalculiX cannot load a UMAT. It does not say so either: it runs a linear elastic example instead. So `build_ccx.sh` compiles CalculiX from the source on dhondt.de with the UMAT linked in: 1.5 minutes the first time, seconds after that.

```sh
scripts/fe/build_ccx.sh <folder>/envs/fe scripts/fe/umat_j2.f <build folder>
export CCX=<build folder>/ccx
```

- In Python: `UserMaterial("ABAQUSNL_J2", [200500, 0.3, 210, 1600], states=1)`. The prefix `ABAQUSNL` makes CalculiX call `umat` with the Abaqus arguments and logarithmic strain.
- CalculiX expands plane elements to solids, so the UMAT gets all six components (`ndi` 3, `nshr` 3). One written for plane stress or shells in Abaqus does not fit without change.
- CalculiX 2.23 gives such a UMAT a wrong stress at the start of each increment, because `umat_abaqusnl.f` never sets the stretch `u0`. The script corrects it. Without that, only UMATs which compute stress from total strain work.
- `umat_j2.f`, on one distorted element up to 5% strain and back, differs from the `*PLASTIC` of CalculiX by 0.05% in force and 0.12 MPa in stress, the difference between hardening in Cauchy and in Kirchhoff stress.

## Choices which matter

- **Eight-node elements with reduced integration (`CPS8R`)** in a **thin model** (`model_thickness`, a hundredth of the real one, forces scaled back). CalculiX has no true plane stress element: it makes a layer of solids whose thickness strain varies in the plane. With four-node elements or the real thickness, the force is up to 1% too high once the specimen yields. `docs/perf-log.md` has the numbers.
- **Four increments per load step** (`--substeps 4` in `specimen.py`), all of one size. CalculiX has no line search here, and larger increments often diverge at first and are cut.
- `*PLASTIC` in CalculiX hardens in Kirchhoff stress, J times the Cauchy stress. In plane stress J - 1 = 0.4 (s11 + s22) / E, about 0.06% at 300 MPa.
- The pitch of the grid is adjusted so that its cells fill the width of the sheet. A point belongs to the specimen if it lies inside the outline.
