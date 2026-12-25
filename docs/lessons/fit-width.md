# No single width of the fit suits every specimen, and a good result can be two errors which cancel

**Lesson.** Wide planes lower Y0 and raise H, noise does the opposite. The default of 2.65 points was found on one specimen, where smoothing alone lowers Y0 by 0.4%. At the tight notches of the second it lowers Y0 by 3%. A narrower window reduces that on exact displacements, but with realistic noise it was worse there. Judge a width on exact displacements **and** on several noise patterns.

**The rule** `sigma sqrt(n / (0.065 Y0 / E))`, at least 2, takes the noise n of one trial. It limits noise only and cannot see how fast the strain changes. Its 6.5% was chosen knowing the truth.

**Width 2 against the default 2.65**, largest error of the flow curve in %, uniform / total, worst of three seeds with realistic images:

| Specimen | Data | 2.65 | 2 |
|---|---|---|---|
| Demonstrator, wide notches, two cameras | exact | 1.62 / 0.74 | 1.00 / 0.46 |
| | noise | 1.83 / 0.77 | 0.82 / 0.66 |
| Hole and tight notches, one camera | exact | 2.98 / 2.84 | 1.82 / 1.81 |
| | noise | 2.50 / 1.78 | 5.83 / 3.48 |

**The records differ about the second specimen.** With the noise model, automatic modes and linear hardening, widths of 2 to 2.5 (uniform) and 1.75 to 2 (total) were best. With speckle images a narrower fit did not help: at width 1.5 the errors of DIC dominate even without noise. The two used different noise, numbers of modes and error measures, so they do not exclude each other. Realistic images are the closest to a real test.

**Example of cancelling.** On the first specimen, sigma 4 gives the best H with noise and the uniform field (1598), while Y0 is wrong by 0.7%.

**Not known**: a rule which sees the strain gradient.

**Records**: [width and order](../agents/records/smoothing-and-local-fits.md#width-and-order), [second specimen](../agents/records/calculix-second-specimen.md#does-the-linear-fit-with-its-width-rule-carry-over), [images of it](../agents/records/riley-images.md#second-specimen-from-calculix), [other candidates](../agents/records/free-edges.md#other-candidates)
