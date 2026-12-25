# Preparing measured data

What we learned about turning DIC data into input for the solver. In most cases here this step, not the solver, made the largest error. This is the short guide. The reasons are in [`lessons`](lessons/README.md), definitions in [`conventions.md`](conventions.md), words in the [glossary](../GLOSSARY.md).

## Before the fit

- **Use the calibration as measured.** Never adjust it, or any other measured value, to make data look better. State the error, and call the data unusable if it is too large.
- **Check axes, signs and the material angle.** The pull is along y; the angle given to the program runs from x to the rolling direction. A symmetric specimen hides a mirrored axis, so compare displacements point by point with a known result.
- **E and nu come first and separately**, from elastic images or elastic unloading. A wrong E [moves the hardening](lessons/youngs-modulus.md): 2.2% in E changed H by 0.7% with total fields, 2.2% with the uniform field and 9% with incremental ones on `full_data`.
- **Images before loading** give the noise, and their mean [removes that of the reference image](lessons/noise-bias.md). About 10 are usual.

## From displacements to strain

- **Choose the strain fit and its window on simulated data of your experiment**, [as below](#choosing-the-strain-fit). The default is only a general one: a linear strain fit, sigma 2.65 (about an 11 x 11 strain window), all rows kept.
- **Every row across the load must be complete.** Virtual work needs all points of a section. Points at notches carry work: removing one ring of them cost more than any smoothing.
- **Follow the [iDICs Good Practices Guide](literature/idics-2025-good-practices-guide.md) for DIC.** Report subset, step size, strain window, virtual strain gauge size and strain noise from static images.
- **Rows at the loaded ends can go**, as the full force passes through every section that is left. Remove them after the fit, so that they still help their neighbours (`--ends N`). With `--method quadratic` remove 8, [because of the corners](lessons/edges-by-kind.md) where a notch meets the end. With the uniform field and noise, keep them. On the real DC04 tests removed rows also moved some results by 3 to 5% and led total fields to false minima, so fit with and without them.
- **Edges cause most of the smoothing error** ([why](lessons/smoothing-edges.md)), because the window is cut there. A linear strain fit (the default) is far better than a Gaussian average; [quadratic near edges, `--method quadratic`,](lessons/quadratic-at-edges.md) is better still on exact displacements, and not always with noise.
- **At tight notches the default window is too wide, but a narrower one is not a safe cure.** It reduces the error on exact displacements (3% to 1.8% in the flow curve) and made it worse with realistic noise (2.5% to 5.8%, uniform field). The suggested width looks at noise only. See [width of the fit](lessons/fit-width.md).
- **Smoothing and noise bias can cancel.** A good result with one width and one noise pattern proves nothing: test on exact displacements and several noise patterns.
- [**Smoothing in time**](lessons/smoothing-in-time.md) can help, and can break incremental fields. It is off by default.

### Choosing the strain fit

1. Simulate the experiment: its shape, a similar material, its camera noise, several seeds.
2. Put the true parameters beside the results, in `data/my_test/dataset.toml`.
3. Identify with each fit, and compare the errors of the flow curve: exact displacements and the worst seed.

```sh
uv run --project scripts/fe scripts/fe/specimen.py --width 24 --height 36 --roi 18 --cut=-12,2.5,5.5,7 --cut=12,-2.5,4.5,6 \
    --pull 0.8 --hardening ludwik --output data/my_test/exact --work data/my_test_work     # needs CCX
uv run --project scripts/dic scripts/dic/images.py --realistic --calculix data/my_test_work --roi 18 --output data/my_test_images
uv run --project scripts/dic scripts/dic/correlate.py --images data/my_test_images --job data/my_test_images \
    --like data/my_test_images/exact --output data/my_test/noise1 --noise 0.41 0.0385 1 --vibration 0.02    # and seeds 2, 3
for set in exact noise1 noise2 noise3; do for method in linear quadratic; do for sigma in 2 2.65 3.5; do
    echo "$set $method $sigma"
    cargo run --release --quiet -- data/my_test/$set --hardening ludwik --fields total --method $method --smoothing $sigma | grep "^300, 1000"
done; done; done
```

```toml
# data/my_test/dataset.toml
youngs_modulus = 200000
poisson_ratio = 0.3
thickness = 1.5
truth = { hardening = "ludwik", y0 = 174, k = 504, n = 0.51 }
```

**What to expect from `--method quadratic`** ([record](agents/records/linear-or-quadratic.md)). It gains at tight notches: 1.8 against 3.0% in the flow curve on exact displacements, uniform and total fields. The linear default was better in these cases:

- **Incremental fields with most images**, on two specimens. On `image_clean` quadratic gives H 9% too low, linear the right value; with noise new in every image up to 24% too low against 9%.
- **The first specimen with noise which is new in every image**: 0.7 against 1.5% (uniform) and 0.15 against 0.85% (total), worst of three seeds.
- **Hill48 from one test pulled at 0 or 90 degrees**: 4.4 against 4.9 to 5.0% in stress, on exact displacements.

## Three dimensions

- **With one camera, motion towards it looks like strain**: 0.5 mm gave 1.7e-3. [Two cameras](lessons/stereo-dic.md) avoid this.
- **Identify in axes which tilt with the sheet.** A tilt of 0.4 degrees moved H by 60 MPa with the uniform field.
- [**Remove bending**](lessons/bending.md) where W is measured (the default). On six real tests the face carried 35 to 215e-6 RMS of strain which the middle does not. The default polynomial is of order 3 (`Bending::DEFAULT_ORDER`); near corners order 4 gave up to 1e-3 against 269e-6 with order 3, neither of them verified. On flat sheets it can add a small error.

## Load steps

- **Too few steps cause errors**, because the strain path is taken as straight within a step. With total fields 14 steps gave 0.24% or less; the uniform field with an anisotropic material can need more than 50.
- **Check by leaving out every second step**, both halves, always with the last step. If the result changes by more than 0.35% in stress or 0.035 in r, or if there are fewer than 10 steps, do not trust it. Not valid for incremental fields. [Why](lessons/load-steps.md)
- **Spread the steps over the test**; do not crowd them near yield.
- **More steps are not always better**: noise which is new in every image adds up along the path.
- Changes of loading speed show up as jumps of the force. The models have no rate, so this cannot be corrected; report it.

## Judging the result

- Compare [**flow curves**](lessons/flow-curve.md), **yield stress and r-values** over the range which was measured, not single parameters: these can change together.
- **A small residual does not prove the model.** A wrong yield criterion can fit the force of its own test within 0.3%. Predict a test which was not used.
- If total fields and fields which stay fixed disagree by more than noise, suspect the model or the data.
