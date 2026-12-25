# Is another specimen shape better than three notched ones?

Our real tests use a sheet specimen with two deep notches. To describe a sheet whose properties depend on the direction, we need three such specimens, cut at different angles. This page tells whether a single specimen of a more complex shape could replace them. The [log](log.md) has all numbers and commands. It is written for agents.

## In short

- **No single specimen of the five other shapes can replace three deep-notched ones** when the strain is calculated from measured displacements.
- **The reason is the strain, not the shape itself.** The other shapes have small radii, and our strain calculation is inaccurate there.
- **We do not know whether one test of another shape is better than one deep-notched test.** The answer changes with a small change of the analysis.
- **All results are simulated**, for one material.

## The idea

A material model for an anisotropic sheet has many parameters. A test can determine them only if it contains enough different stress states. Many papers therefore propose specimens with holes, slots or curved notches, which produce tension, shear and compression at the same time. If one such specimen were enough, we would save tests.

We selected five shapes from the literature and compared them with the deep-notched specimen. The [gallery](gallery.md) shows all six, with their strain and stress states.

| Shape | Special feature |
|---|---|
| Deep-notched | two wide notches; few stress states |
| Spline notch | small notches with several curves |
| D specimen | large and unsymmetrical, with a thin arm |
| Hourglass | two holes and a narrow neck; a small area is stretched in both directions |
| Perforated cross | several holes; the widest range of stress states |
| Compliant | slanted slots, found by a computer optimisation |

## What we did

We simulated every shape with the same material. It follows the Yld2000-2D model, with parameters similar to DC04 steel. Since we chose the material, we know the error of each identification. All identifications used sensitivity-based virtual fields, which give most weight to the points whose stress reacts to a parameter.

We made the comparison in three steps, each closer to a real test:

1. **Exact strain** from the finite element (FE) model.
2. **Exact displacements** from the FE model. We calculate the strain from them, as in a real test, by fitting a plane to the displacements around each point. We call this the linear strain fit.
3. **Displacements with noise**, three times with different noise.

The main measure is the largest error of the yield stress over all directions of the sheet.

## What we found

**With exact strain, every shape works.** One test finds the material within about 2%, and three tests at different angles within 0.25%. The deep-notched specimen is then the weakest single test, because it has the fewest stress states.

**With strain from displacements, the order changes.** The table shows the error of the yield stress with noise. Each number is the middle one of three repetitions.

| Tests | Error of the yield stress |
|---|---|
| Three deep-notched tests, at 30, 45 and 60 degrees | 0.3 to 0.6% |
| Two deep-notched tests, at 30 and 60 degrees | 0.6% |
| One spline notch test | 1.6 to 1.7% |
| One deep-notched test | 1.5 to 4.2% |
| One hourglass test | 2.7% |

Where the table gives a range, the result depends on one choice: whether we leave out eight rows of points at each loaded end. For the single deep-notched test, this choice decides whether it is as good as the spline notch or clearly worse. We therefore cannot say which of the two is better.

The other three shapes are worse or not reliable. The perforated cross has an error of 4 to 5%. With the D specimen and the compliant specimen, some fits end at a wrong material.

**The cause is the strain calculation.** A plane cannot follow the strain near a small radius, where it changes quickly. Even with exact displacements, the largest strain in the perforated cross is 39% too low. In the deep-notched specimen it is only 5% too low. More angles do not help, because the same error occurs at every angle. A strain fit with a curved surface near the edges reduced the error of three of the five shapes, but none became as good as the deep-notched specimen.

The compliant specimen has an additional problem. Its slots are narrow, so the strain fit reaches across them and combines the displacements of both sides. This creates strain which does not exist. The problem concerns every specimen with narrow slots, and [issue 61](https://github.com/AleksanderMarek/vfm_rust/issues/61) describes it.

**Two tests instead of three.** The author asked whether two tests could be enough. The best pair was again the deep-notched specimen, at 30 and 60 degrees. Two different shapes at the same angle were not better.

## What was decided

- **We keep the deep-notched specimen for now.** The author decided not to continue with the spline notch.
- **Rows at the loaded ends are left out only if a simulation of the same test shows a benefit.** There is no general rule.

## What is not proven

- **We tested one material and one level of noise.** Three repetitions show the scatter only roughly.
- **The noise was added to the displacements**, not to images. Real errors at edges are larger, so shapes with small radii would probably be even worse.
- **The simulation assumes a thin sheet without stress through the thickness.** For radii smaller than the thickness this is not realistic. We also did not check whether the specimens buckle.
- **The comparison assumes the correct material model.** We did not test which shape would best reveal a wrong model.

## Further reading

- [Which specimen for a uniaxial machine](specimen-geometries.md): the study of the literature behind the choice of shapes.
- [Tests with two loading axes](biaxial-tests.md): a study of the literature. No simulation was done. [Issue 48](https://github.com/AleksanderMarek/vfm_rust/issues/48) proposes one.
- [Outlines, dimensions and meshes](specimen-shapes.md) of the six shapes.
