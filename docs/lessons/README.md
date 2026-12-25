# Lessons

What we learned about the solver and its tools, one line for each lesson. Each document starts with the lesson, says when it holds, and links to the full record in [`docs/agents/records`](../agents/records/README.md). How the project got here: [`history.md`](../history.md). How to use this on measured data: [`data-preparation.md`](../data-preparation.md). Findings about one material or paper: [`studies`](../../studies/README.md).

## The whole chain

- [**The step from displacements to strain makes the largest error**](whole-chain.md), not DIC, camera noise or the solver: 1.6% in the flow curve against 0.1% with exact F (uniform field, one specimen).

## Solver speed

- [**The gain came from the solver itself**](solver-speed.md): a new return mapping gave a factor of 6.5 and SIMD another 6.5, memory layout only 1.14. A power law costs 3.4 times linear hardening.
- [**From displacements to F takes about 10 ms**](gradient-speed.md) for 50 steps, and memory is now the limit.

The present times are in [`speed.md`](../speed.md).

## Accuracy and virtual fields

- [**With exact strain the solver returns the parameters within 0.4%**](solver-accuracy.md). FE stress at edge points is no reference.
- [**Total sensitivity fields are the most robust choice**](sensitivity-fields.md); incremental ones react most to noise, to E and to filters in time.
- [**A small dX harms incremental fields once load steps are fine**](perturbation-size.md); total fields hardly react.
- [**Whether a test has enough load steps shows only if the fit is repeated with half of them**](load-steps.md): no limit on the strain increment works.
- [**A wrong E moves the hardening**](youngs-modulus.md), and DIC data do not show which E is right.
- [**One test determines the flow curve, not Y0, K and n**](flow-curve.md): K and n correlate by 0.99.

## From displacements to strain

- [**Smoothing goes wrong where an edge cuts the window**](smoothing-edges.md): fit planes instead of averaging.
- [**No single width suits every specimen**](fit-width.md), and a good result can be two errors which cancel.
- [**Quadratics near edges remove much of the bias**](quadratic-at-edges.md), but do not win with strong noise at tight notches, so they are not the default.
- [**Corners where a notch meets a loaded end do the harm**](edges-by-kind.md): remove rows there with `--ends 8` if you use quadratics, and prefer total fields.
- [**Filtering in time helps some fields and breaks others**](smoothing-in-time.md), so it is off by default.
- [**Remove bending where W is measured**](bending.md); its size near the outline is not verified.

## Noise

- [**Strain noise biases the parameters**](noise-bias.md), and repeating the test does not show it.
- [**Holding the stress through false elastic steps helps with strong noise**](elastic-unloading.md), and is wrong where the test really unloads.

## FE and images

- [**CalculiX matches Abaqus only with eight-node elements in a thin model**](finite-elements.md): 0.06% in force. Mesh, element and increments move the flow curve by less than 0.1%, far less than preprocessing.
- [**Rendered images are accurate enough**](synthetic-images.md); it is their noise which must be realistic. Ideal images have less than half the real scatter.
- [**Two cameras avoid false strain**](stereo-dic.md), if the axes tilt with the sheet and edge points are chosen with care.

## Materials

- [**One uniform field does not determine Hill48**](hill48.md); sensitivity-based fields do, if the model holds.
- [**Judge Yld2000-2D by yield stress and r-value against angle**](yld2000.md), not by its `alphas`.

## Adding to it

A new measurement goes to [`docs/agents/records`](../agents/records/README.md), with its command, date and limits. Its lesson goes here: change the document of the topic, or add one with a line in this list. Keep a lesson below about 500 words and state the present conclusion only.
