# Lessons

These pages explain what we learned about the solver and its tools. Each page answers one question and says when the answer does not hold. The [history](../history.md) tells how the project got here. [Preparing measured data](../data-preparation.md) turns the lessons into instructions. Findings about one material or one paper are in the [studies](../../studies/README.md).

## Words which appear on many pages

- **Flow curve**: the yield stress as a function of the plastic strain. We judge most results by the largest error of the flow curve, because single parameters can be misleading.
- **Uniform virtual field**: the simplest virtual field. Every point counts in proportion to its volume.
- **Sensitivity-based virtual fields (SBVFs)**: virtual fields which the program calculates. They give more weight to points whose stress reacts to a material parameter. Without another word, we mean total SBVFs, the default.
- **Linear strain fit**: the default way from displacements to strain. A plane is fitted to the displacements around each point, and its slope gives the strain.
- **First specimen, second specimen, first demonstrator**: older simulated tests with known parameters. The first specimen has two equal, wide notches. The second specimen has a hole and two tight notches. The first demonstrator is a sheet 24 mm wide with two unequal, wide notches. The records call it the demonstrator.
- **The specimen of the public dataset**: a sheet 45 mm wide with two round notches of radius 11 mm. The page [One test through the whole chain](../demonstrator.md) shows it.

The [glossary](../../GLOSSARY.md) explains further terms.

## The whole chain

- [Calculating strain from displacements makes the largest error](whole-chain.md), larger than that of DIC, camera noise or the solver. Shaking cameras make repeated tests differ.

## From displacements to strain

- [Do not average displacements near an edge](smoothing-edges.md): a fitted plane gives a better strain there.
- [No strain fit suits every specimen](strain-fit.md), so choose it on simulated data of your experiment.
- [Smoothing in time can help or do harm](smoothing-in-time.md), so it is switched off.
- [Remove the strain caused by bending](bending.md), but do not trust its size near the edges.

## Noise

- [Noise in the strain shifts the parameters](noise-bias.md), and repeating the test does not show it.
- [Holding the stress in false elastic steps](elastic-unloading.md) helps with strong noise, but is wrong if the test really unloads.

## Accuracy and virtual fields

- [With exact strain, the solver returns the correct parameters](solver-accuracy.md).
- [SBVFs with the total sensitivity are the most robust choice](sensitivity-fields.md).
- [The perturbation dX matters for incremental SBVFs](perturbation-size.md), but hardly for the default ones.
- [To check the number of load steps, repeat the identification with half of them](load-steps.md).
- [A wrong Young's modulus changes the hardening](youngs-modulus.md), and DIC data do not reveal it.
- [One test determines the flow curve](flow-curve.md), but not each parameter of the hardening law.

## Anisotropic materials

- [The uniform virtual field does not determine Hill48 from one test](hill48.md), but SBVFs can.
- [Judge Yld2000-2D by yield stress and r-value](yld2000.md), not by its parameters.

## Simulated tests and cameras

- [CalculiX agrees with Abaqus](finite-elements.md) only with eight-node elements in a very thin model.
- [Drawn images are accurate enough](synthetic-images.md), but their noise must be realistic.
- [Two cameras avoid false strain](stereo-dic.md), if the axes follow the sheet and the edge points are chosen with care.

## Speed

- [The speed came from a better equation](solver-speed.md), not from the layout of the memory. The present times are in [Speed of the solver](../speed.md).

## Adding a lesson

1. Put the new measurement into [`docs/agents/records`](../agents/records/README.md), with its command, data, date and limits.
2. Change the page of the topic here, or add a page with one plain sentence in this list. State only the present conclusion.
3. Follow the skill `.claude/skills/technical-docs/SKILL.md` for the text.
