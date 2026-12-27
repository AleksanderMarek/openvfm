# Test data from CalculiX

Specimen geometry and material in, a dataset folder out: displacements on a DIC grid and the force, optionally with exact strain, deformation gradient and stress. The material is von Mises with linear or Ludwik hardening, Hill48 or Yld2000-2D by a Fortran UMAT, or, from Python, another UMAT. Every script explains its options with `--help`.

```sh
export CCX=<path to ccx>    # see Installing CalculiX below
uv run --project scripts/fe scripts/fe/specimen.py --shape hole-notches \
    --output data/fe_hole_notches --exact data/fe_hole_notches_exact \
    --size 0.7 --size-at-cuts 0.25 --pull 0.4 --ramp 1.5 --threads 6
uv run --project scripts/fe scripts/fe/noise.py \
    --input data/fe_hole_notches --output data/fe_hole_notches_noise1 --seed 1
cargo run --release -- fe_hole_notches --method linear --smoothing 2.6
```

- `specimen.py`: the pipeline. A shape is a rectangular sheet less ellipses, which are holes, or notches where they cross the edge: `--cut X,Y,R` or `X,Y,RX,RY,ANGLE`, repeated. `--work` keeps the files of CalculiX, `--reuse` exports them again on another grid.
  `--points NX,NY`, `--centroids`, `--small-strain` and `--clamped` are for the test of the 2017 paper (`--shape paper-2017`, command in `studies/paper_2017/log.md`).
  `--hardening ludwik` with `--y0`, `--k`, `--n` gives Y = Y0 + K p^n instead of linear hardening with `--y0`, `--h`; see [below](#ludwik-hardening). `model.json` in every folder records the law and its parameters.
- `noise.py`: noise of DIC on exact displacements, with the correlation of overlapping subsets. `--mm-per-pixel grid --step 9` takes the pixel size from the grid of the data. Give every test its own seed.
- `compare_abaqus.py`: runs an Abaqus mesh in CalculiX and compares displacements and force at every load step.
- `shapes.py`, `outline.py`: specimens with other outlines, see [below](#other-outlines).
- `regions.py`: where a specimen deforms, how far its region moves, and what the camera sees at the start and the end.
- `fe.py`, `mesh.py`: the parts, to use from Python. `solve` also takes a `UserMaterial`.
- `hill_dn.sh`, `section_force.py`, `integration_points.py`, `umat.py`: see [Hill48](#hill48) and [Yld2000-2D](#yld2000-2d).
- `shells.py`: from Python only. A sheet of real thickness which bends, held by a measured motion on two cuts: ux, uy, uz and the slopes of uz at every node and load step. The other edges are free and the force is a result. It uses one layer of solids, because the shells of CalculiX stood still with a measured motion. `studies/dc04/forward.py` is an example.
- `test_fe.py`, `test_outline.py`, `test_shells.py`: `uv run --project scripts/fe --with pytest pytest scripts/fe`.

## Other outlines

`--shape spline-notch`, `d-specimen`, `hourglass`, `perforated-cross` or `compliant`; with `-x1.25`, `-x1.5` and `-x2.2` the first, third and fourth scaled up for our 1.5 mm sheet. [`studies/specimens/specimen-shapes.md`](../../studies/specimens/specimen-shapes.md) has drawings, sources, and what is measured or assumed.

```sh
uv run --project scripts/fe scripts/fe/specimen.py --shape hourglass --clamped --output <folder> --exact <folder>
uv run --project scripts/fe --with matplotlib scripts/fe/draw_shapes.py studies/specimens/figures
```

- **A new shape** is a function in `shapes.py`: closed loops of `Line`, `Arc` and `Spline` in mm, the outer one first, then holes. `rounded` makes a polygon with radii at its corners, `mirrored` the other half. State the source of each dimension. The two ends must be straight, along x, the lowest and highest lines.
- **Elements** have an eighth of the radius at each curve, but at least `--size-at-cuts` and at most `--size`.
- **Region and field of view**: `VIEWS` in `shapes.py` has the edge of interest of each shape and the movement of its region from FE. `region_for` finds height and pitch, `picture` the field of view.
- `deep-notched-tall` is the sheet of `deep-notched` with a region that holds the whole notch.
- **The grid** spans the widest row of the region, so it is not centred on x = 0 for the D. `--width`, `--height`, `--cut` and `--points` do not apply. `scripts/dic` does not know these shapes yet.
- **Areas** in `area.csv` are those of the parts of cells inside the outline. A cell with its centre outside gives its part to the nearest point. The uniform field then agrees with the reaction within about 0.05%. Sheets with ellipses keep whole cells, so that old data can be made again; `--exact-areas` changes that and removes the 0.14% of the deep-notched specimen.
- **Whole sections**: virtual work needs every piece of every row, bridges included. `specimen.py` prints how many pieces have no point.

## Ludwik hardening

```sh
uv run --project scripts/fe scripts/fe/specimen.py --shape hole-notches --hardening ludwik \
    --output data/fe_ludwik --exact data/fe_ludwik_exact \
    --size 1.0 --size-at-cuts 0.35 --pull 0.4 --ramp 1.5 --threads 2
cargo run --release -- fe_ludwik_exact --hardening ludwik
```

This mesh is coarse, 2428 elements, and takes about 10 minutes on a busy machine. The default parameters are about those of DC04 steel: E = 200000, nu = 0.3, Y0 = 174, K = 504, n = 0.51.

`*PLASTIC` takes a table with straight lines between its points. The slope of the law is infinite at zero, so the points are at 2 (i / N)^(2 / n), which gives all lines the same error. The table is at most 0.01 MPa below the law, with 187 points for n = 0.51. CalculiX takes at most 200, so for a smaller n or a larger K the lines are farther away: 0.03 MPa for n = 0.3 and K = 900, 0.06 MPa for n = 0.1. It ends at a plastic strain of 2; beyond its last point CalculiX keeps the yield stress constant.

## Installing CalculiX

Run this once, from the root of the repository:

```sh
sh scripts/fe/install_ccx.sh
```

It puts CalculiX 2.23 and gfortran from conda-forge into `$HOME/.local/share/vfm-fe` (about 1.3 GB, 210 MB to download) and prints the line which sets `CCX`:

```sh
export CCX="$HOME/.local/share/vfm-fe/envs/fe/bin/ccx"
```

Run that line in every new shell, or add it to your shell profile yourself. Another folder can be given as the argument. It needs Linux on x86-64 and `curl`, but no root. It downloads micromamba 2.10.0-1, stops if its SHA-256 is wrong, and creates the environment of `environment.yml`. Run again, it only prints the line.

## Fortran UMATs

The packaged CalculiX cannot load a UMAT. It does not say so either: it runs a linear elastic example instead. So `build_ccx.sh` compiles CalculiX from the source on dhondt.de with the UMAT linked in: 1.5 minutes the first time, seconds after that.

```sh
scripts/fe/build_ccx.sh $HOME/.local/share/vfm-fe/envs/fe scripts/fe/umat_j2.f <build folder>
export CCX=<build folder>/ccx
```

- In Python: `UserMaterial("ABAQUSNL_J2", [200500, 0.3, 210, 1600], states=1)`. The prefix `ABAQUSNL` makes CalculiX call `umat` with the Abaqus arguments and logarithmic strain.
- CalculiX expands plane elements to solids, so the UMAT gets all six components (`ndi` 3, `nshr` 3). One written for plane stress or shells in Abaqus does not fit without change.
- CalculiX 2.23 gives such a UMAT a wrong stress at the start of each increment, because `umat_abaqusnl.f` never sets the stretch `u0`. The script corrects it. Without that, only UMATs which compute stress from total strain work.
- `umat_j2.f`, on one distorted element up to 5% strain and back, differs from the `*PLASTIC` of CalculiX by 0.05% in force and 0.12 MPa in stress. The cause is not known.

## Hill48

`umat_hill.f` is Hill48 with Ludwik hardening, in the parameters of `src/constitutive/hill_plasticity.rs`. It needs its own CalculiX (`JOBS` sets the threads of the first build), which runs `*PLASTIC` as well:

```sh
JOBS=8 scripts/fe/build_ccx.sh $HOME/.local/share/vfm-fe/envs/fe scripts/fe/umat_hill.f $HOME/.local/share/vfm-fe/umat_hill
export CCX=$HOME/.local/share/vfm-fe/umat_hill/ccx
scripts/fe/hill_dn.sh data/hill_dn <work folder>    # five angles of pull at once
cargo run --release --example hill_fe -- check
cargo run --release --example hill_fe -- fit
```

- One test: `specimen.py --hardening ludwik --hill S22,S33,S12 --angle DEGREES`. The angle runs from x to the rolling direction, positive towards y, so it is 90 minus the angle of the pull. Rows run along +Y, so nothing is mirrored.
- **Shear yield stresses through the thickness** (s13, s23) are isotropic, Y0 / sqrt(3), unless given in Python (`Hill`). Plane stress does not determine them.
- The material axes turn with the material: CalculiX gives an `ABAQUSNL` material ln U and takes Cauchy stress in the frame turned by R, components 11, 22, 33, 12, 13, 23 with engineering shear. An element which stretches and shears while it turns by 60 degrees agrees with the stress update alone within 0.001 MPa.
- `solve` stops if CalculiX lacks the UMAT.
- `umat.py` calls a UMAT from Python without CalculiX, also in plane stress. It needs the gfortran of the environment, or another one in `FC`.
- `section_force.py` integrates the stress over sections and compares with the reaction.
- `integration_points.py WORK <data>/<pull>_points --roi MM` writes F and stress at the integration points. `yld2000_fe -- check` then compares the stress update there too, where plane stress holds (below 0.5 MPa through the thickness): on the grid, interpolated stress is wrong where bending changes its sign inside an element.
- The tests need `CCX_HILL` set to this CalculiX, else those which run it are skipped.

## Yld2000-2D

`umat_yld2000.f` is Yld2000-2D with Ludwik hardening, in the parameters of `src/constitutive/yld2000.rs`. It needs its own CalculiX too. Copy the folder of another build first to compile only the UMAT:

```sh
cp -r $HOME/.local/share/vfm-fe/umat_hill $HOME/.local/share/vfm-fe/umat_yld2000    # optional
JOBS=8 scripts/fe/build_ccx.sh $HOME/.local/share/vfm-fe/envs/fe scripts/fe/umat_yld2000.f $HOME/.local/share/vfm-fe/umat_yld2000
export CCX=$HOME/.local/share/vfm-fe/umat_yld2000/ccx
MATERIAL=yld2000 scripts/fe/hill_dn.sh data/yld2000_dn data/yld2000_dn/work
cargo run --release --example yld2000_fe -- check
```

- Another specimen: `SHAPE=hourglass PULLS=45` before `scripts/fe/hill_dn.sh`, and `YLD2000_DN=<its folder>` before the example.
- One test: `specimen.py --hardening ludwik --yld2000 A1,...,A8[,EXPONENT] --angle DEGREES`, exponent 6 by default, angle as for Hill48.
- **From plane stress to solids.** The criterion is defined for plane stress only. The UMAT puts s11 - s33, s22 - s33 and s12 in it, so pressure has no effect, and adds the shears through the thickness as Hill48 does: seq^2 = f^2 + (Y0/s13)^2 s13^2 + (Y0/s23)^2 s23^2, where the yield stresses s13 and s23 are Y0 / sqrt(3) unless given in Python (`Yld2000`). This is an assumption about what plane stress tests cannot show. With s33 = s13 = s23 = 0 it is Yld2000-2D itself.
- The tests need `CCX_YLD2000` set to this CalculiX, else those which run it are skipped.

## Yld2000-2D whose surface changes

`umat_evolving.f` is the same material, but its eight alphas are functions of the equivalent plastic strain. A test can then be simulated in which the yield surface changes its shape during plastic deformation. `evolving.py` writes the parameters (`EvolvingYld2000`). `studies/dc04/hardening.sh` shows how to build and use it. With constant alphas it equals `umat_yld2000.f`.

## Choices which matter

- **Eight-node elements with reduced integration (`CPS8R`)** in a **thin model** (`model_thickness`, a hundredth of the real one, forces scaled back). CalculiX has no true plane stress element: it makes a layer of solids whose thickness strain varies in the plane. With four-node elements or the real thickness, the force is up to 1% too high once the specimen yields. `docs/agents/records/calculix-second-specimen.md` has the numbers.
- **Four increments per load step** (`--substeps 4` in `specimen.py`), all of one size. CalculiX has no line search here, and larger increments often diverge at first and are cut.
- `*PLASTIC` in CalculiX 2.23 hardens in Cauchy stress. Earlier versions of this text said Kirchhoff stress, but in uniaxial tension at 1000 MPa, where J - 1 = 0.2%, the Cauchy stress follows the law within 0.014% up to 2% strain (`test_hardening_is_in_cauchy_stress`). CalculiX overstates plastic strain a little in large increments: 0.03 to 0.06% of stress at 10% strain with small ones, up to 0.2% with increments of 0.9% strain.
- **Plane stress holds on average, not at each integration point.** In a mesh with elements of 0.6 to 1.6 mm, the stress through the thickness is 2.3 MPa RMS and up to 52 MPa at the end of the hole-notches test. At points where it is below 0.2 MPa, the stress update here gives the FE equivalent stress within 0.08 MPa. So compare parameters or force with FE, or stress at integration points with little stress through the thickness (`integration_points.py`).
- The pitch of the grid is adjusted so that its cells fill the width of the sheet. A point belongs to the specimen if it lies inside the outline.
