# Use of the command line

This page shows how to identify material parameters with the command line. To work from Python, use the [Python package](../python/README.md) instead.

## Your own test

1. **Put the measured data in one folder.** The points must lie on a regular grid whose rows and columns are aligned with the axes.

   | File | Content |
   |---|---|
   | `X.csv`, `Y.csv` | coordinates of the points before loading, in mm |
   | `Ux/<step>.csv`, `Uy/<step>.csv` | displacements of the points, in mm, one file for each load step, starting with `0.csv` |
   | `Uz/<step>.csv` | only for DIC with two cameras: displacement towards the cameras, in mm |
   | `FGlob.csv` | measured force at each load step, in N |

   Leave a point empty, or write NaN, where there is no material. [Preparing measured data](data-preparation.md) explains how to choose the points and the settings.

2. **Describe the test** in a file `dataset.toml` in the same folder:

   ```toml
   thickness = 1.5          # mm
   youngs_modulus = 200000  # MPa
   poisson_ratio = 0.3
   ```

3. **Run the identification** from the root of the repository:

   ```sh
   cargo run --release -- path/to/test --fields total
   ```

   `--fields total` selects the sensitivity-based virtual fields (SBVFs), which are less sensitive to noise. Without this option, the program uses the uniform virtual field.

The program prints the parameters and the remaining difference between internal and external virtual work. Without further options, it uses the yield criterion of von Mises with linear hardening. It then finds the yield stress Y0 and the hardening modulus H.

You can also give the values of `dataset.toml` as options, for example `--thickness 1.5`. An option has priority over the file.

If you have calculated the strain with another program, you can give the strain instead of the displacements. `cargo run --release -- --help` describes the files, and lists all options.

## Datasets of this project

Some datasets have a name, which replaces the path. They are not part of the repository, see [Setup](setup.md#data).

```sh
# exact strain from an FE model, uniform virtual field
cargo run --release -- exact_linear

# displacements from DIC, SBVFs
cargo run --release -- full_data_displacement --fields total

# hardening law of Ludwik: the parameters are Y0, K and n
cargo run --release -- fe_ludwik_exact --hardening ludwik
```

## Anisotropic materials and several tests

The yield criteria Hill48 and Yld2000-2D describe a material whose yield stress depends on the direction. One test is often not enough to find their parameters, so the program can fit several tests together.

1. **Put the folders of the tests in one folder.** Values which all tests share go in a `dataset.toml` beside them.
2. **Give each test its material angle**, in the `dataset.toml` of the test. The material angle runs from the horizontal axis x to the rolling direction, in degrees, positive towards y. It is 90 degrees minus the angle between the pull and the rolling direction ([conventions](conventions.md#material-angle)). The program prints both angles, so check them.

   ```text
   sheet/
     dataset.toml        youngs_modulus = 200000
                         poisson_ratio = 0.3
                         thickness = 1.5
     pull_30/
       dataset.toml      material_angle = 60
       X.csv  Y.csv  Ux/  Uy/  FGlob.csv
     pull_45/
       dataset.toml      material_angle = 45
       ...
     pull_60/
       dataset.toml      material_angle = 30
       ...
   ```

3. **Run the identification** with a yield criterion:

   ```sh
   # Hill48, three tests together
   cargo run --release -- sheet --yield hill48 --hardening ludwik --fields total

   # Yld2000-2D with the exponent 6; add --exponent 8 for the exponent 8
   cargo run --release -- sheet --yield yld2000 --hardening ludwik --fields total

   # Hill48, one test only
   cargo run --release -- sheet/pull_45 --yield hill48 --fields total
   ```

The program starts from six different points and tells you which of them reach the best result. Compare the yield stress and the r-value at different angles, not the parameters themselves, because different parameters can describe the same material.

The program uses every folder which contains data. It names the folders which it leaves out. To fit only some of the tests, make a new folder with links to them: `ln -s /path/to/pull_30 sheet/pull_30`. If you must not change the original data, make a real folder for each test, write its `dataset.toml` there, and link only the data files.

## Further results

**Flow curve.** With the hardening law of Ludwik, compare the flow curves and not the parameters K and n. One test determines the flow curve well, but K and n alone poorly ([lesson](lessons/flow-curve.md)).

**Load steps.** `--check-steps` shows whether the test has enough load steps. The program leaves out every second load step, identifies again, and reports how much the flow curve changes ([lesson](lessons/load-steps.md)).

**Files.** `--write DIR` stores the deformation gradient, the strain, the stress and the virtual work of every load step as CSV files.

**Maps.** The following command writes a page with maps of the results to `target/view/`. It works for the von Mises criterion with linear hardening.

```sh
cargo run --release --example view -- full_data
```

To call the solver from your own Rust code, use the module `vfm_rust::fast`. `cargo doc --open` shows examples.
