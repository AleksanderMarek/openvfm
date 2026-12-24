# Hill48 from a perforated cruciform, virtual and real

Coppieters, Hakoyama, Debruyne, Takahashi, Kuwabara, 2018. Two papers: *Inverse Yield Locus Identification using a biaxial tension apparatus with link mechanism and displacement fields* (virtual, read in full), and *Inverse Yield Locus Identification of Sheet Metal Using a Complex Cruciform in Biaxial Tension and Digital Image Correlation* (real, read in parts through a tool which summarises pages).

## What they did

- Low carbon steel, 1.2 mm, laser cut cruciform with a central hole. A link mechanism pulls both axes in a tensile machine, with load cells in the arms.
- FEMU of Hill48. The virtual material follows Yld2000-2D and changes with strain, so Hill48 is the wrong model on purpose.

## Main results

- **Virtual**: stress states cover much of the first quadrant, but cluster between uniaxial tension and plane strain at 45° to the arms. The largest plastic strain in the measured area is about 0.14.
- The Hill48 result depends on the number of load steps and on boundary conditions, less on DIC settings.
- **Real**: error in force 0.94% with the force in the cost function, 14.2% with strain only, 25.7% for Hill48 from r-values, 6.8% for Yld2000-2D from conventional tests.
- **The Hill48 set from the cruciform did not reproduce tension at 45°.** The authors regard it as valid for that experiment only.

## What it means for us

- The same finding as ours on notched tests (`studies/anisotropy_fe/log.md`, "Hill48 fitted to a Yld2000-2D material"): a wrong criterion fits the force of its own test and fails elsewhere. A biaxial test does not cure that. It shows the error only if it is held back as a check.
- Force belongs in the cost function. In VFM it is there by construction, and no displacement boundary conditions are needed.

## Where we differ or disagree

- One load step in the real case; we use all.

## Open questions

- How would Hill48 from notched tests predict this cruciform, and the other way round?

## Reference

Virtual: Journal of Physics: Conference Series 1063 (2018) 012039. [doi:10.1088/1742-6596/1063/1/012039](https://doi.org/10.1088/1742-6596/1063/1/012039). CC BY 3.0. Real: Proceedings 2 (2018) 382. [doi:10.3390/icem18-05208](https://doi.org/10.3390/icem18-05208). Open access.
