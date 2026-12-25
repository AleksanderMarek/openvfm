# Glossary

The words of this project. For the strain fit, avoid "planes" and "order" alone: say which quantity is fitted.

## Method

- **Virtual fields method (VFM)**: a method which finds material parameters from measured strain and force. It uses the principle of virtual work to check whether the calculated stress is in equilibrium with the measured force.
- **Virtual field**: a displacement field chosen by us, not measured. It decides how much each point counts in the check of equilibrium.
- **Uniform virtual field**: the simplest choice. Every point counts in proportion to its volume.
- **Sensitivity-based virtual fields (SBVFs)**: virtual fields which the program calculates. A point counts more if its stress reacts strongly to a change of a material parameter. There is one virtual field for each parameter.
- **Total and incremental SBVFs**: total SBVFs use the reaction of the stress itself, incremental SBVFs its change within one load step. **SBVFs without another word are total SBVFs, the default choice.** Say "total" only where the two are compared. In the program: `--fields total` and `--fields incremental`.
- **Frozen SBVFs**: SBVFs which are calculated once, before the identification, for a material without anisotropy. They do not change while the parameters change. Normal SBVFs are calculated again when the parameters change. Frozen SBVFs are not chosen by hand. The logs for agents and the DC04 program call them `fixed`.
- **Manual virtual fields**: virtual fields which a person writes down as formulas, for example the three of the 2020 paper.
- **Load step**: one image together with its measured force.
- **Flow curve**: the yield stress as a function of the plastic strain.
- **Exact data**: data which come directly from an FE model, without images, DIC or noise. Say what is exact: displacements, or strain.

## From images to displacements

- **Subset**: the square of pixels which DIC matches between two images, for example 21 x 21 pixels. It gives one displacement.
- **Step size**: distance between neighbouring DIC points, in pixels, for example 8. Not a **load step**, which is one image with its force.

## From displacements to F

- **Strain fit**: a polynomial fitted to Ux and Uy around each point. Its slopes at the point give F.
- **Linear strain fit**: terms 1, X, Y. Also called a plane in older documents. `--method linear`, the default.
- **Quadratic strain fit (near edges)**: terms up to X², XY, Y² where an edge cuts the window, linear elsewhere. `--method quadratic`.
- **Strain window**: the points used in one fit, N x N. In MatchID its size is the setting. Here it is `2 ceil(3 sigma) + 1` points wide, but the outer ones hardly count.
- **Sigma**: standard deviation of the Gaussian weights in the strain window, in points (`--smoothing`, default 2.65).
- **Virtual strain gauge**: the length on the specimen which one strain value depends on, `(N - 1) x step + subset` in pixels.
- **Complete window**: one without missing points. **Near edges** means that the window is not complete.

In a complete window the quadratic terms do not change the slope at the centre. So quadratic everywhere is the same as quadratic near edges, with the same window.

**Sigma against an equally weighted window**, both complete, as N = factor x sigma:

| Equal in | Factor | N for 2.65 |
|---|---|---|
| noise of the slope | 4.1 to 4.2 | 11 |
| smoothing along the direction of the slope (X³ for d/dX) | 4.4 to 4.5 | 12 |
| smoothing across it (XY² for d/dX) | 3.5 | 9 |

The second number is for weights which are not cut off at 3 sigma.

With sigma 2.65, a step of 8 and a subset of 21 pixels, the virtual strain gauge is thus about 101 pixels. Checked by `strain_windows_compare_as_the_glossary_says` in `tests/local_fit.rs`.

## Bending

- **Polynomial for W**: one polynomial in X and Y fitted to the displacement out of the plane over the whole specimen, in each image. Its second derivatives give the bending strain, which is removed from F. Default: order 3 (`--bending remove`). It has nothing to do with the strain fit.
