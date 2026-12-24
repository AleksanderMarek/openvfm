## Large deformation against the reference

- ln V and R computed from F match the strain and `Rmatdef` in the .mat file to 1.4e-15.
- Internal work from `src/fast` differs from the scalar reference by at most 1.3e-9 of its peak, for a uniform and for a general time-varying field.
- An independent Python prototype gave SSR 9725 instead of 9735 N² (J = 1), and force ratios up to 1e-5 lower. The CSV area, rounded to six decimals, is 3e-6 larger in total than the area in the .mat file; this probably explains the difference but was not tested.

## Accuracy on the exact FE dataset

At the true parameters, `src/fast` differs from the FE stress by (s11, s22, s12) = (0.27, 0.61, 0.43) MPa RMS and (26.6, 87.4, 44.5) MPa maximum. It differs from the scalar reference by at most 1.0e-5 MPa there.

- All errors above 5 MPa come from 30 of the 13670 points, each in the outermost cell on the curved notch edges. Without them the maximum is 4.6 MPa and the RMS is (0.13, 0.11, 0.06) MPa.
- At these points the FE strain and FE stress disagree with each other: at the worst one, elastic strain computed from the FE stress leaves 0.78e-3 equivalent strain unexplained, while the FE stress never exceeds 139 MPa (yield is 210).
- How the FE results were put on the grid is not recorded in the file, so the cause is not established.
