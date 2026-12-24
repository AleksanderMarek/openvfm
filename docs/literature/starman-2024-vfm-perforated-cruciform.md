# Which Yld2000-2D parameters VFM sees in a perforated cruciform

Starman, Zhang, Lava, Halilovič, Coppieters, 2024. *Identifiability analysis of material identification using nonlinear VFM.* Read in full.

## What they did

- Virtual test of the perforated cruciform on DC04, 1.2 mm, with Yld2000-2D and Swift hardening, from synthetic images.
- Sensitivity-based virtual fields, as in our 2017 method.
- Sensitivity, collinearity and correlation of the eight `alphas`. **Nothing was identified, and noise was not studied.**

## Main results

- With all `alphas` free, only α7 is reliable. The test behaves much like tension at 45°, because stress is highest at the fillets (p. 1764 to 1766).
- With α7 fixed, for example from a tensile test at 45°, α1, α2, α5 and α8 can be found together. Their largest correlation is 0.36.
- They advise to fix the remaining parameters as well.

## What it means for us

- The only study we could read of our own method on a cruciform. It is a warning: two loaded axes do not by themselves determine Yld2000-2D.
- The data are richest at 45° to the arms. Cutting the sheet at 45° would put the best data along RD and TD (our inference).
- Notched tests at three angles determine all eight `alphas` on exact data here, so the cruciform starts behind.

## Where we differ or disagree

- They judge `alphas`. We judge yield stress and r-value against direction, since some `alphas` change together at no cost.

## Open questions

- How large are the errors after identification, with noise?
- Do physical unknowns change the picture, as in the [later study](starman-2026-single-test-cruciform.md)?

## Reference

Materials Research Proceedings 41 (2024) 1761-1768. [doi:10.21741/9781644903131-195](https://doi.org/10.21741/9781644903131-195). CC BY 3.0.
