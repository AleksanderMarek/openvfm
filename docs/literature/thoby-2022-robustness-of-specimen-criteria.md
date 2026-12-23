# Robustness of specimen design criteria

Thoby, Fourest, Langrand, Notta-Cuvier, Markiewicz, 2022. *Robustness of specimen design criteria for identification of anisotropic mechanical behaviour from heterogeneous mechanical fields.* Read in full, as the postprint.

## What they did

- Took four published specimens: NOTCHED (R10, 45 mm wide), Σ, D, and OPTIMIZED from topology optimisation (sec. 2.2, Fig. 3). All at 45° to the rolling direction.
- Simulated them in aluminium AA2198-T351 with the Bron-Besson yield function, up to a largest plastic strain of 0.15 (sec. 2).
- Made synthetic images with the noise of a real 12 MP camera, at 0.017 to 0.031 mm per pixel (Table A1), and ran DIC.
- Ranked the specimens twice: by I_T, the spread of stress states, and by the value of the VFM cost function at the **true** parameters, with three manual virtual fields (secs. 3.3 and 3.4). The second would be zero without errors in the measurement chain.

## Main results

| | I_T from FE (Fig. 10) | Cost, images without noise | with noise | with noise, smoothed (Fig. 15) |
|---|---|---|---|---|
| NOTCHED | 0.186 | **0.046** | 1.27 | **0.055** |
| Σ | 0.259 | 1.03 | 4.94 | 0.93 |
| D | 0.249 | 0.39 | **1.03** | 0.94 |
| OPTIMIZED | **0.329** | 2.41 | 5.47 | 0.46 |

- **The two criteria rank differently.** The shape with the widest spread has the largest error from DIC alone; the one with the least spread has the smallest.
- **The measurement chain changes I_T itself**: +33% for NOTCHED, where noise adds false states, and -17 to -24% for the others (sec. 3.3). Biased data can cover more of the yield surface than the real states do (Fig. 13).
- Filling values at the edge from the nearest point makes the largest local strain errors (Figs. 11 and 12), but adds little to the cost by itself (Fig. 15).
- A second speckle pattern changes the order of the others. NOTCHED stays first (Fig. 16).
- The authors still call the D the most promising, as a compromise between both criteria (sec. 4).

## What it means for us

- Do not choose a specimen by spread of states. Put every candidate through the whole chain, as our demonstrator can.
- *Inference*: their second criterion is close to our residual at the true parameters. We can compute it at no extra cost and compare with Fig. 15.
- *Inference*: the notched shape is a hard baseline because its fields are smooth, so DIC and smoothing do little harm.
- Test more than one speckle pattern, not only several noise seeds.

## Where we differ or disagree

- The cost at the true parameters measures bias in equilibrium, not error in parameters. The authors say that it does not show whether each parameter can be identified (sec. 4). A shape could score well because its fields contain little information.
- We use sensitivity-based virtual fields, which they suggest as further work (sec. 4). *Inference*: this could change the ranking.
- Preferring the D does not follow from Fig. 15, where it has the largest cost after smoothing, level with Σ.
- They have no experiment and one material.

## Open questions

- Is the ranking the same for error of the yield surface with our fields and our edge treatment?
- How much of the cost of Σ, D and OPTIMIZED comes from points near edges? They do not separate it.

## Reference

Computational Materials Science 207 (2022) 111260. [doi:10.1016/j.commatsci.2022.111260](https://doi.org/10.1016/j.commatsci.2022.111260). Postprint: [hal-03636642](https://hal.science/hal-03636642), without an open licence, so linked only.
