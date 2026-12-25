# Glossary

Words for the way from displacements to strain. Avoid "planes" and "order" alone: say which quantity is fitted.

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
