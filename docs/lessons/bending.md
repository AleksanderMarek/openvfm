# Remove bending where W is measured; its size near the outline is not verified

**Lesson.** DIC sees one face of the sheet, and the solver needs the strain of its middle. Second derivatives of one polynomial for W in each image give the difference. On six real tests, order 4 removes 35 to 215e-6 RMS of strain at the last step, against noise of 4 to 41e-6. The opposite sign fits worse in all six, so the correction is real. **What order 4 adds to order 2 is less certain**, and the default is order 3 (`Bending::DEFAULT_ORDER`, the user's decision).

**Order of the polynomial**

- From order 3 to 4 the residual of W falls most in five of six tests. Orders 5 and 6 add noise for little residual. At order 4 some shape is still missed: 1.6 to 2 times the unloaded residual is left.
- The largest strain removed goes from 105 to 147e-6 at order 2 to 604 to 1030e-6 at order 4, mostly near corners. There it rests on the polynomial and not on data around the point.
- With fields which stay fixed, orders 2 and 3 fit the same within 2%, and better than order 4 in four of six tests.
- Order 3 follows W slightly better than order 2 in four of the six tests and equally in the other two, with 140 to 269e-6 near the outline. On the flat sheet of the demonstrator it fits as order 2 does, while order 4 gives up to 14 times the SSR of bending kept (uniform field, noise).
- **What order 3 may cost**: with total fields DN-60-2 reached the good minimum only with orders 4 and 5, and DN-60-1 from raw displacements with 4 and not with 2. Order 3 does not reach it there either, but with `--method quadratic` it does.
- **On the real tests orders 2 and 3 give the same parameters** (0.2% where rows at the ends are removed), and order 4 others, by up to 3% with total and 8% with fixed fields. Which is right is not known. See the [log](../../studies/dc04/log.md#order-of-the-bending-polynomial-on-the-real-tests).

**On flat sheets removal should do nothing.** The error of the flow curve with total fields changes by at most 0.3 points. With the uniform field there is one clear loss, from 1.6 to 4.6% (`stereo_clean_exact`). Before removal that set gives Y0 = 207.2 and H = 1567. The stereo record has the same values for a fault since corrected (points with only 0.4 of their subset on the specimen). So it is probably an old set, and not typical. The largest other loss is 0.35 points.

**Thinning is not bending.** The face also recedes as the sheet thins. This is taken out of W with J from narrow planes (sigma 1), as wide ones gave false bending at notches. Leaving the thinning in fits better in four of six tests. The correction follows from the kinematics, so it stays, but the fits do not confirm it.

**A plausible result does not show that a correction is right.** With the wrong sign one test reached a single, reasonable minimum, with 4 times the residual.

**Limits**: six tests, two with a poor calibration (4.7 and 4.8 pixels).

What this changed for DC04 is in the [studies](../../studies/README.md).

**Records**: [bending removed](../agents/records/bending.md), [order 3 by default](../agents/records/bending.md#order-3-by-default-2026-12-24), [points on the edge](../agents/records/stereo-dic.md#fe-specimen-50-load-steps)
