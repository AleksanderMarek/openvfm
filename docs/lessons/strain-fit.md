# No strain fit suits every specimen: choose it on simulated data

**In short.** The strain fit has three settings which change the error near edges: the size of the window, the kind of surface which is fitted, and the number of rows removed at the loaded ends. Each of them helped on one specimen and did harm on another. The default is therefore only a general choice. Test it on [simulated data of your own experiment](../data-preparation.md#choosing-the-strain-fit).

## The question

The linear strain fit calculates the strain at a point in one step. It fits a plane to the displacements of the points around it, and the slope of the plane gives the strain. These points form the strain window. Their weights fall with the distance from the centre, and sigma is the width of this fall-off, in points. The default sigma is 2.65.

A plane assumes that the strain is uniform inside the window. Near a tight notch it is not, and the calculated strain is wrong. The page [Strain near edges](../open-problems/strain-near-edges.md) explains the cause and lists everything we tried. This lesson tells what each setting does, and what that means for your choice.

## How we compared

We used specimens with a known material. Two of them matter most here:

- **The first demonstrator** has two unequal, wide notches.
- **The second specimen** has a hole and two tight notches, so its strain changes more quickly.

For each strain fit we identified the flow curve from exact displacements and from realistic images with three different noise patterns. The errors below are the largest error of the flow curve. For noisy data we give the worst of the three patterns.

## A smaller window

A smaller window follows the strain better but removes less noise. We reduced sigma from 2.65 to 2 and used the uniform virtual field, which counts every point in proportion to its volume:

| Specimen | Data | Default window | Smaller window |
|---|---|---|---|
| First demonstrator | Exact displacements | 1.62% | 1.00% |
| First demonstrator | With noise | 1.83% | 0.82% |
| Second specimen | Exact displacements | 2.98% | 1.82% |
| Second specimen | With noise | 2.50% | 5.83% |

On the first demonstrator the smaller window was better in both cases. On the second specimen, it more than doubled the error with noise. Sensitivity-based virtual fields (SBVFs), which give more weight to points whose stress reacts to the parameters, behaved in the same way.

Two other comparisons on the second specimen do not agree with each other. With a simple model of the noise, windows with sigma between about 1.75 and 2.5 were best. With images, a sigma of 1.5 did not help. They used different noise and different measures of the error, so they do not exclude each other. The realistic images in the table are the closest to a real test.

**The program suggests a sigma**, based on the noise in your data. This rule looks only at the noise. It cannot see how quickly the strain changes, so its suggestion can be too large at tight notches.

## A curved surface near the edges

The quadratic strain fit (`--method quadratic`) fits a curved surface instead of a plane where an edge cuts the window. The surface can follow a change of the strain, but it amplifies noise more. The window is therefore 1.5 times wider at the outermost points.

- **Without noise it is much better.** With the uniform virtual field, the error fell from 1.62% to 0.20% on the first demonstrator, and from 2.98% to 1.82% on the second specimen.
- **With noise at tight notches the result is mixed.** The uniform virtual field gained. With SBVFs, the error was 1.81% instead of 1.78%. This difference is smaller than the scatter between noise patterns, so the two fits are equal there.
- **On our first specimen it was clearly worse** when the noise was new in every image. This specimen has wide notches. With SBVFs, the error rose from 0.15% to 0.85%.
- **Incremental SBVFs** use only the change of the sensitivity in each load step. With them, the quadratic strain fit was worse on most image data.

Before the test on the second specimen, we had decided that a new default must never be worse than the linear strain fit with noise. The quadratic strain fit missed this condition. The later comparison on 28 datasets confirmed that it does not win everywhere, and the author decided to keep the linear strain fit as the default.

With SBVFs, the linear strain fit profits from luck on the second specimen. The noise shifts the result in the opposite direction, and the two errors partly cancel.

## Rows removed at the loaded ends

The measured region ends at two cuts through the material, one towards each grip. Every section across the specimen carries the full force. We can therefore remove rows at these two ends after the fit, and the virtual work is still complete (`--ends N`). This is not true for the points at notches: their part of the virtual work would be missing.

**The corners do the harm.** Where a notch meets a loaded end, the window is cut on two sides. The quadratic strain fit is least accurate there. We tested an anisotropic material without noise. These corners were only 2% of the points, but they caused an error of 3 to 4% in the stress. With exact strain in the corners, about 0.1% was left. The residual did not reveal the problem, because the errors cancel in the sum over a section.

**With SBVFs and the quadratic strain fit**, 8 removed rows were promising. This combination was no worse than the default in every case of four simulated specimens. We noticed this only after our planned comparison had ended, so it needed another test. The other data did not confirm it:

- On one of three sets of images of the first specimen, the combination was slightly worse than the default: 0.61% against 0.55%.
- On the real DC04 tests, removed rows turned some good results into wrong solutions with implausible parameters.

**With the uniform virtual field and noise**, keep all rows. On the second specimen, 8 removed rows raised the error of the quadratic strain fit from 2.0% to 4.5%.

**If the measured region ends outside the notches**, it has no such corners. On a simulated specimen of this kind, 8 removed rows made the result worse.

The default therefore removes no rows.

## What follows

1. Simulate your experiment and compare the strain fits, [as described here](../data-preparation.md#choosing-the-strain-fit).
2. Judge each strain fit twice: on exact displacements, and on several noise patterns. A good result with one noise pattern can be two errors which cancel. For example, a very wide window (sigma 4) once gave an almost perfect hardening modulus, while the yield stress was 0.7% too low.
3. If you use the quadratic strain fit with SBVFs, try it with `--ends 8` as well, and compare with all rows.

## Limits

- Except for the DC04 tests, all data are simulated, with three noise patterns for most datasets and one speckle pattern for most images.
- The kinds of edges were tested on clean outlines. The program recognises an edge from the pattern of the points, so it treats a ragged straight side as a notch.
- A mixed method (`--method by-edge`) uses the quadratic strain fit only at notches and holes. It was no better than the quadratic strain fit at all edges.
- The points at the edge represent cells which the outline cuts. Using the true area of these cells helps only if the strain is exact.

**Records**: [linear or quadratic, 28 datasets](../agents/records/linear-or-quadratic.md), [free edges](../agents/records/free-edges.md), [kinds of edges](../agents/records/edges-by-kind.md), [size of the window](../agents/records/smoothing-and-local-fits.md#width-and-order), [second specimen](../agents/records/calculix-second-specimen.md#does-the-linear-fit-with-its-width-rule-carry-over), [its images](../agents/records/riley-images.md#second-specimen-from-calculix), [DC04 tests](../../studies/dc04/log.md#edges-on-the-real-tests), [region which ends outside the notches](../../studies/specimens/log.md)
