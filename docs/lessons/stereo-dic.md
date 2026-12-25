# Two cameras avoid false strain, if the axes tilt with the sheet and edge points are chosen with care

**Lesson.** With one camera, a motion of 0.5 mm towards it looks like 1.7e-3 of strain, more than the strain at first yield (about 1.0e-3). With two cameras the bias of strain is at most 9e-6 for every motion tried. In the plane, stereo is no worse than 2D DIC. W scatters several times as much as U and V.

**Two faults which interior errors did not show**

- **Tilt looks like strain.** With displacements in fixed axes, a tilt of 0.36 degrees and thinning moved H by 62 MPa with the uniform field, on exact displacements. Total fields moved by 5 MPa. Displacements are now written in axes which tilt with the sheet.
- **Points at edges.** pyvale correlates the background with the specimen. With points down to 0.4 of a subset on the specimen, and the tilt kept, the uniform field gave 207.22 and 1566.9 instead of 203.97 and 1731.4. Points now need 0.6.

**When it holds**

- Virtual cameras 20 degrees apart, without lens distortion.
- **The calibration is better than a real one.** Its share of the errors does not show, but the plate is perfect here. This does not say how good a real calibration is.
- One limit set beforehand was missed: scatter of U and V, 0.0033 and 0.0034 against 0.003 pixels. It comes from DIC under stretch.
- Thinning alone costs 2D DIC little: about -1.1 to -1.3e-4 at 10% stretch.

**Records**: [stereo DIC](../agents/records/stereo-dic.md)
