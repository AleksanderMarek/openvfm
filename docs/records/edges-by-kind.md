## Each kind of edge for what it is

2026-12-24, issue 37, synthetic part. `edge_kinds` tells edges apart from the pattern of measured points alone, `--method by-edge` uses quadratics at notches and holes and planes at straight sides and loaded ends, `--ends N` removes N rows at each loaded end after the fit. The real tests are left for the computer which has them.

### Protocol, committed before the comparison

Written after the cause of the misses at 0 and 90 degrees was found on the exact displacements of `data/hill_dn` (below), so those five sets are known. Nothing else was run with the new methods: not the demonstrator, not the hole specimen, no images, and the decision specimen has no identification at all.

- **Development**: the demonstrator (realistic stereo images); the hole with two notches (realistic 2D images, rendered anew, so its noise is not that of "Free edges"); the deep-notched Hill48 specimen pulled at 0 and 90 degrees (realistic stereo images, new), each angle alone. 30, 45 and 60 degrees are reported.
- **Decision**: a specimen made for this and used for nothing else: 24 x 44 mm, elliptical notch of 3.5 x 2 mm at y = 3 (radius 1.1 mm at its root, tighter than any before), round notch of 2 mm on the other side at y = -4, hole of 1.8 mm between. Von Mises with Ludwik hardening (`third`, realistic 2D images), and Hill48 pulled at 0 and 90 degrees (`third_hill`, exact displacements only).
- **Data**: exact displacements; images without noise; seeds 1 to 3 (`--noise 0.41 0.0385 SEED --vibration 0.02`); the same with the noise near free edges raised by 1.4, as in "Free edges".
- **Measures**: von Mises: largest error of the flow curve, uniform and total fields. Hill48: largest error of stress and of r over all angles, total fields. Incremental fields are reported, not judged.
- **Candidates**: the default (`linear`), `quadratic` and `by-edge`, each with 0, 2, 4 or 8 rows removed at each loaded end; and `by-edge` with planes also where a notch meets a loaded end, with 0, 2 and 4.
- **Conditions**, against the default without removed rows: (1) smaller error on exact displacements; (2) no larger error on the worst seed; (3) the same with raised noise. In both measures (uniform and total, or stress and r), on every specimen which has the data.
- **Choice on development data**: of the candidates which meet all conditions there, or of all if none does, the smallest mean over the four sets (demonstrator, hole, 0, 90 degrees) of the worst case over exact displacements, seeds and raised seeds, in % of flow curve or stress. Within 0.1 points of the best, the fewest removed rows win, then the simpler fit (`linear`, `quadratic`, `by-edge`).
- **Decision**: the chosen one and the default on the decision specimen, once. It is proposed as the default only if it meets (1) to (3) there, and on Hill48 is also within 3% and 0.2. `quadratic` is shown beside them, no part of the rule. "No larger" means as printed, to 0.01 points and 0.001 in r.
- **True areas** of cells cut by the outline need the outline, which a real test does not give for free, so they are no candidate. The chosen method and the exact F are shown with and without them.

### Choice, committed before the decision specimen

No candidate meets all conditions on the development data. Every `quadratic` and `by-edge` fails on the hole specimen with noise (uniform or total fields), every `linear` with removed rows as well. So the smallest mean of the worst cases decides: **`linear` with 8 rows removed at each loaded end**, 4.55%, against 5.28 (`quadratic`, 8 rows), 5.32 (`by-edge`, 8 rows) and 8.69 (default). The two pulls along the material axes dominate this mean: with noise their errors are 5 to 25% with every method. The decision specimen has not been identified yet.
