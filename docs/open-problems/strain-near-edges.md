# Open problem: strain near edges

## Problem

The strain which we calculate from measured displacements is inaccurate close to the edges of a specimen. This is the largest error in the whole chain from images to material parameters.

The size of the error depends on the shape of the specimen. In our first demonstrator, a sheet with two wide notches, the flow curve is wrong by up to 1.6%, although the displacements are exact. In a specimen with tight notches it is wrong by up to 3%. If we give the solver the exact strain instead, the error is about 0.1%. The solver is therefore not the cause.

## What we understand

To calculate the strain at a point, we fit a plane to the displacements of the points around it. We call this the linear strain fit, and it is the default. The slope of the plane gives the displacement gradient, and the gradient gives the strain. Two things go wrong near an edge:

- **The strain changes quickly there**, most of all at a tight notch. A plane assumes that the strain is uniform inside the strain window, the group of points used for the fit, so the fit smooths out the peak.
- **Part of the window lies outside the specimen.** Inside the specimen, the errors on opposite sides of a point cancel. At an edge there are points on one side only, and the errors remain.

A smaller window reduces both errors but lets more noise through, and noise also changes the material parameters. The best window therefore depends on the specimen and on the noise.

The two kinds of error can cancel. A result close to the true value does not prove that the strain is right. We therefore judge each method both without noise and with several noise patterns.

We are confident about this explanation, because we can compare the strain with the exact strain of the FE model. We have tested it on synthetic data only. The lesson [on the strain fit](../lessons/strain-fit.md) gives advice for the choice of the settings.

Narrow slots cause a separate error. The window then reaches across the slot and mixes displacements of two parts which are not connected. We know the cause and have an idea for the repair ([issue 61](https://github.com/AleksanderMarek/openvfm/issues/61)).

## What we tried

- **A quadratic strain fit near edges** is the best method so far. Without noise it reduces the error on both specimens. With strong noise and tight notches it was slightly worse than the linear strain fit with SBVFs. On the first specimen, with noise which was new in every image, it was clearly worse: 0.85% against 0.15%. The author decided to keep the linear strain fit as the default. ([record](../agents/records/linear-or-quadratic.md))
- **A smaller window** halved the error on the first demonstrator, which has wide notches, and more than doubled it on the specimen with tight notches and noise. ([record](../agents/records/free-edges.md#other-candidates))
- **A cubic fit in a wide window** amplified the noise too much at tight notches. ([record](../agents/records/free-edges.md#other-candidates))
- **Removing the points next to all free edges** made the flow curve worse than any smoothing method did, because these points carry part of the load. ([record](../agents/records/free-edges.md#removing-points-at-free-edges))
- **Removing rows at the two loaded ends** helps the quadratic strain fit, because the corners between a notch and a loaded end are its worst points. With noise and the uniform virtual field it can double the error, and it did not help on the real DC04 tests. It also makes the result worse if the measured region ends outside the notches. ([record](../agents/records/edges-by-kind.md))
- **A finer DIC grid near the edges** gave no gain. (issue 37)
- **Smoothing in time** helped on the first specimen and made incremental SBVFs much worse on the second. ([lesson](../lessons/smoothing-in-time.md))

## When we stop

The author set this limit on 2026-12-25: we accept the present accuracy, and choose the fit for each experiment on simulated data of that experiment. Other general methods may exist. [Issue 62](https://github.com/AleksanderMarek/openvfm/issues/62) collects them for the future, and work on them starts only with the agreement of the author.

## Issues

| Issue | What it adds | State |
|---|---|---|
| [#57](https://github.com/AleksanderMarek/openvfm/issues/57) | The decision to keep the linear strain fit as the default | closed |
| [#60](https://github.com/AleksanderMarek/openvfm/issues/60) | A tool which chooses the fit from a simulation of the user's own test | open |
| [#61](https://github.com/AleksanderMarek/openvfm/issues/61) | Repair of the fit across narrow slots | open |
| [#27](https://github.com/AleksanderMarek/openvfm/issues/27) | How to choose smoothing before a test is analysed | open |
| [#30](https://github.com/AleksanderMarek/openvfm/issues/30) | A window which adapts to the strain | open, parked until #27 |
| [#62](https://github.com/AleksanderMarek/openvfm/issues/62) | Methods which were not tried yet | open, for the future |
| [#37](https://github.com/AleksanderMarek/openvfm/issues/37) | The comparison of fits near edges | closed |
