# Virtual tests for the Virtual Fields Method

Version 1.0. This dataset holds simulated tension tests of notched steel sheets. The material parameters are known, so you can check what an identification returns.

All tests come from finite element models in CalculiX. For the noisy data, we drew images of the deformed specimen as two cameras would see it, added camera noise, and measured the displacements by stereo digital image correlation (DIC).

## Contents

| Folder | Content |
|---|---|
| `von_mises/exact` | One test, with exact fields from the FE model. It checks a solver without the errors of DIC. |
| `von_mises/noisy` | The same test, measured by DIC on noisy images. |
| `yld2000/30`, `45`, `60` | Three tests of an anisotropic sheet, measured by DIC on noisy images. The name is the angle between the pull and the rolling direction, in degrees. |
| `fe_models` | Mesh, nodal displacements (mm) and force (N) of each FE model, as NumPy files. They are needed only to draw the images again. |
| `settings.toml` | Settings and seeds of the images, the noise and the DIC. |
| `SHA256SUMS` | Checksums of all files. |

## Files of a test

Values are rounded to 7 significant digits. Each CSV file is a grid of points, and an empty cell or `nan` is a point outside the specimen. The files `0.csv`, `1.csv`, ... are the load steps. The undeformed state is not included.

| File | Quantity | Unit |
|---|---|---|
| `X.csv`, `Y.csv` | position before loading; the pull is along y | mm |
| `area.csv` | volume of material at each point: its area times the thickness of 1.5 mm | mm³ |
| `FGlob.csv` | force, one line for each load step | N |
| `F/c11`, `c12`, `c21`, `c22` | deformation gradient | |
| `strain/c11`, `c22`, `c12` | exact logarithmic strain in the axes x and y, only in `von_mises/exact`; `c12` is the tensor shear strain, half the engineering shear strain | |
| `stress/` | exact stress, only in `von_mises/exact` | MPa |
| `Ux/`, `Uy/` | displacements | mm |

All tests use the same specimen: a sheet 45 mm wide, with a round notch of radius 11 mm at each side.

**The noisy tests were measured on a larger area than an identification should use.** The strain at a point is calculated from the displacements around it, so it is less accurate at the border of the measured area. The key `trim` in `dataset.toml` therefore leaves out 8 rows of points at each loaded end. The remaining area is 27.9 mm high and contains the whole notch, and its strain has data on both sides of the cut. The program does this by itself. If you use other software, please leave out these rows.

In the noisy folders, F was calculated once from `Ux` and `Uy`. A plane was fitted to the displacements around each point, with Gaussian weights of standard deviation 2.65 points. No correction for bending was made. The logarithmic strain follows from F as ½ ln(F Fᵀ), with the matrix logarithm. The displacements are in axes which tilt with the sheet.

For `von_mises/noisy`, we compared the result with the FE model. The displacement of a point has an RMS error of about 0.011 pixels, or 0.2 µm. After the plane fit, F has an RMS error of about 50 microstrain inside the specimen, and of 70 to 100 microstrain near the notches and side edges.

The settings in each folder make the program start from F. The option `--from displacements` starts from `Ux` and `Uy` instead.

Each test has its own speckle pattern, calibration and camera noise, as separate experiments would. One seed for each test makes them:

| Test | Seed |
|---|---|
| `von_mises/noisy` | 1 |
| `yld2000/30` | 2 |
| `yld2000/45` | 3 |
| `yld2000/60` | 4 |

## True parameters

E = 200000 MPa and nu = 0.3 for all tests. The yield stress is Y = Y0 + K p^n, where p is the equivalent plastic strain.

| Material | Y0, MPa | K, MPa | n |
|---|---|---|---|
| von Mises | 174 | 504 | 0.51 |
| Yld2000-2D | 164 | 459 | 0.43 |

Yld2000-2D has the exponent 6 and alpha 1 to 8 = 1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010. Different sets of alpha can describe the same material, so compare the yield stress and the r-value instead:

| | 0° | 45° | 90° | equibiaxial |
|---|---|---|---|---|
| Yield stress at a plastic strain of 0.002, MPa | 195.7 | 204.1 | 198.6 | 223.1 |
| r-value | 1.907 | 1.350 | 2.048 | |

For von Mises, compare the flow curve and not only the parameters, because errors of Y0, K and n partly cancel. For plastic strains from 0.001 to 0.18, our program gave these RMS errors of the flow curve:

| Data | Uniform virtual field | Sensitivity-based virtual fields |
|---|---|---|
| `von_mises/exact` | 0.03% | 0.02% |
| `von_mises/noisy` | 0.50% | 0.34% |

## Check the files

`SHA256SUMS` has the SHA-256 of every file. This command, run in the folder of the dataset, compares them:

```sh
sha256sum --check --quiet SHA256SUMS
```

It prints nothing if all files are correct. If you downloaded only some of the zip files, add `--ignore-missing`. In a clone of the program, `python3 scripts/dataset/download.py --check` does the same on every system.

## Use with the program

These commands run in a clone of [vfm_rust](https://github.com/AleksanderMarek/vfm_rust). The first one fits the three Yld2000-2D tests together, starting from F. The second one fits the von Mises test.

```sh
cargo run --release -- <dataset>/yld2000 --yield yld2000 --hardening ludwik --fields total
cargo run --release -- <dataset>/von_mises/noisy --hardening ludwik --fields total
```

## How it was made

The tag `dataset-v1.0` in the repository of the program marks the version which made the data. Its commit was `COMMIT` at that time. The script `scripts/dataset/make_dataset.py` made all folders. The FE models came from CalculiX 2.23 with these commands:

```sh
scripts/fe/specimen.py --shape deep-notched-tall --clamped --exact-areas \
    --hardening ludwik --e 200000 --nu 0.3 --y0 174 --k 504 --n 0.51 --ramp 1.5 --steps 50
SHAPE=deep-notched-tall PULLS="30 45 60" MATERIAL=yld2000 scripts/fe/hill_dn.sh OUTPUT WORK
```

You can draw the images again without CalculiX. The command is at the top of `settings.toml`. On the computer which made the dataset, this gave identical displacements; round them to 7 significant digits before you compare.

## Licence

CC BY 4.0.
