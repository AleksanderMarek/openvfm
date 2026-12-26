# How many load steps are enough

2026-12-24, issue 45, synthetic part. The solver takes the strain path as straight within a load step. The real DC04 tests are in [the log of that study](../../../studies/dc04/log.md#load-steps-of-the-real-tests).

**In short**

- **Total fields need few steps**: with exact F and steps spread over the test (`ramp`, `even`) the step error is at most 0.08% with 14 steps and 0.10% with 10 for Hill48, and 0.19 and 0.20% on `demo`. Yld2000-2D needs more: 0.24 and 0.44%. The 34 to 39 steps of the real tests would cost 0.02% on this Hill48 material.
- **The uniform field with Hill48 needs far more**: three pulls together are 0.6 to 0.8% off with 36 steps, 0.3 to 0.4% with 50 to 56.
- **The size of the steps does not tell whether there are too few.** The same steps change the reconstructed force by about 0.1% (three Hill48 tests, 14 steps), and the result by 0.08% with total and 2.5% with uniform fields, which determine the material less well. So **the first rule failed**: no measure of step size separates good from bad tests. The rule which works repeats the fit with every second step.
- **Spread the steps over the test.** Many steps near yield and few later is the worst choice.
- **With noise, more steps can be worse.** With independent noise in every image, 224 steps are worse than 28 on `demo`.

## Protocol

Written and committed before the first fit:

- **Data**: FE runs with many load steps, one increment each; coarser tests leave out load steps, always keeping the last. To set the rule: `demo` (the demonstrator, 224 steps) and `hill30`, `hill45`, `hill60` (deep-notched, Hill48, 200 steps). To judge it: `hole` (tight notches, Ludwik 300, 600, 0.2, 192 steps) and `yld2000_dn` (50 steps).
- **Which steps are kept.** Step i of N lies at the pull (i / N)^r of the last one, rounded to a step which exists: `ramp`, r = 1.5, as in the FE models so far; `even`, r = 1, as images at a constant rate at constant speed; `early`, r = 3, many steps near yield. A second set with i - 1/2 in place of i shows how much the place of the steps matters at the same N. From measured data every k-th step is kept, counted back from the last, and for k = 2 the other half too, with the last.
- **Step error**: change against the fit with all steps of the same data and fields. Von Mises: largest relative difference of the flow curves. Hill48 and Yld2000-2D: largest RMS difference of the curves in tension from 0.002 to 0.1, and of r, over every 5 degrees.
- **Enough** means a step error of at most **0.5%** in stress and 0.05 in r. That is the spread between noise seeds which the demonstrator then allowed, a fourth of the 2 to 3% between repeats of a real test.
- **A rule passes** if on `hole` and `yld2000_dn` it misses no test with an error above 0.5% and flags at most 20% of those below 0.25%. With noise, the full DIC data must not be flagged.

## Step error with exact F

Stress, %, against the fit with all steps; the larger of two placements of the steps:

| Case | Fields | `even` 28 | 14 | 10 | 5 | `ramp` 28 | 14 | 10 | 5 | `early` 14 | 10 | 5 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `demo` | uniform | 0.08 | 0.15 | 0.33 | 0.73 | 0.11 | 0.24 | 0.35 | 0.65 | 0.38 | 0.53 | 0.91 |
| `demo` | total | 0.10 | 0.19 | 0.20 | 0.56 | 0.06 | 0.12 | 0.18 | 0.36 | 0.17 | 0.24 | 0.44 |
| `demo` | incremental | 0.73 | 0.85 | 0.93 | 1.38 | 0.25 | 0.37 | 0.64 | 0.98 | 0.34 | 0.47 | 0.72 |
| `hill45` | total | 0.03 | 0.07 | 0.08 | 0.18 | 0.04 | 0.07 | 0.08 | 0.17 | 0.13 | 0.16 | 0.27 |
| `hill45` | incremental | 0.25 | 0.95 | 1.12 | 0.23 | 0.18 | 0.16 | 0.23 | 0.40 | 0.22 | 0.23 | 0.77 |
| **`hill`, 30+45+60** | **uniform** | **0.79** | **2.55** | **4.41** | **3.79** | **0.83** | **1.86** | **2.49** | **9.21** | **1.83** | **2.74** | **7.79** |
| `hill`, 30+45+60 | total | 0.04 | 0.08 | 0.09 | 0.21 | 0.03 | 0.06 | 0.08 | 0.17 | 0.08 | 0.11 | 0.23 |
| `hole` | uniform | 0.03 | 0.07 | 0.09 | 0.13 | 0.03 | 0.06 | 0.08 | 0.14 | 0.07 | 0.10 | 0.16 |
| `hole` | total | 0.01 | 0.01 | 0.02 | 0.04 | 0.01 | 0.01 | 0.01 | 0.04 | 0.01 | 0.02 | 0.08 |
| `hole` | incremental | 0.02 | 0.05 | 0.26 | 0.86 | 0.02 | 0.08 | 0.10 | 0.29 | 0.08 | 0.22 | 0.39 |

- `yld2000_dn` has 50 steps only: with 10 steps 0.19 (`even`), 0.44 (`ramp`) and 0.78 (`early`), r included.
- **The error falls like 1 / N**: 0.24, 0.11 and 0.05% with 14, 28 and 56 steps (`demo`, uniform, `ramp`).
- **It is path error.** With the same residuals and the whole path, uniform and total fields return the fit of all steps within 0.02% in most cases. The choice of the residuals matters for incremental fields (up to 0.4%) and for Hill48 with the uniform field (up to 1.3%).
- Incremental fields are the most sensitive on `demo` and `hill45`, and erratic: 0.23% with 5 steps, 1.12 with 10.

## Which steps matter

Twelve steps divided between the parts of the history before and after a median plastic strain of 0.2%, step error in %:

| 12 steps, early + late | 2 + 10 | 4 + 8 | 6 + 6 | 8 + 4 | 10 + 2 |
|---|---|---|---|---|---|
| `demo`, uniform | 0.28 | 0.27 | 0.30 | 0.40 | 0.55 |
| `demo`, total | 0.16 | 0.13 | 0.15 | 0.20 | 0.19 |
| `hill45`, total | 0.07 | 0.11 | 0.23 | 0.46 | 1.33 |

**By the rule set before, the answer is mixed**: on `hill45` the late part matters 80 times more, on `demo` with total fields neither is twice the other. In practice 2 to 4 of 12 steps near yield are enough and the rest belongs after it, which steps at a constant rate give by themselves.

## The first rule failed

A threshold on one measure, set on `demo` and Hill48. False alarms among the tests with an error below 0.25%:

| Measure | Threshold | Set on: missed, false alarms | `hole` | `yld2000` |
| --- | --- | --- | --- | --- |
| N, number of steps | 45 | 0 of 46, 117 of 174 | none, 74 of 92 | 0 of 7, 11 of 12 |
| A, strain increment, % | 0.275 | 0 of 46, 121 of 174 | none, 62 of 92 | 0 of 7, 11 of 12 |
| E, stress, every 2nd step, % | 0.150 | 0 of 46, 118 of 174 | none, 66 of 92 | 0 of 7, 11 of 12 |
| **G, result, every 2nd step, %** | 0.102 | 0 of 46, **69 of 174** | none, **23 of 92** | 0 of 7, **10 of 12** |

Also tried, with 120 to 144 (B, C, D) and 85 (F) of 174 false alarms on the first set: plastic increment, increment at first yield, turning of the path, change of the force with half the steps.

- **G was chosen and failed**: 25 and 83% false alarms against a limit of 20%. The others are worse on the data they were set on. `hole` has no test above the limit even with 5 steps.
- With noise, the turning of the path and the changes of stress and force are flagged for nearly every set of DIC data: they measure noise.

## The second rule

Added after the first had failed, and before its new data were looked at. The change G estimates the step error itself, so its threshold needs no fitting: **warn below 10 steps, or if leaving out every second step changes the result by more than 0.35% in stress or 0.035 in r**, 0.7 times the limit. New data: `double` (another FE specimen, Ludwik 250, 400, 0.35, 192 steps) and `hill-axes` (pulls at 0, 45 and 90 degrees together, 50 steps). Tests with at least 10 steps:

| Data | Missed | False alarms | Error / change G: median, largest |
|---|---|---|---|
| `demo` uniform; total | 0 of 2; none | 2 of 30; 1 of 37 | 0.78, 1.45; 0.85, 1.48 |
| `hill45` total | none | 0 of 37 | 0.79, 1.54 |
| `hill` uniform; total | 0 of 25; none | 0 of 4; 0 of 37 | 0.51, 0.75; 0.75, 1.25 |
| `hole` uniform; total | none | 0 of 33; 0 of 33 | 0.97, 1.43; 0.67, 1.93 |
| `yld2000` total | 0 of 1 | 1 of 10 | 0.69, 2.04 |
| **new: `double`** uniform; total | none | 0 of 33; 0 of 33 | 0.76, 1.44; 0.81, 1.39 |
| **new: `hill-axes`** uniform; total | **0 of 10**; none | **2 of 2**; 0 of 13 | 0.50, 1.11; 0.58, 0.79 |
| incremental: `demo`; `hill45`; `hole` | **4 of 8; 1 of 4**; none | 3 of 15; 8 of 31; 5 of 32 | 1.18, 5.89; 0.83, 2.65; 0.41, 1.07 |

- **It passes on the new data**: none of 10 missed, 2 of 81 false alarms. All 10 which it had to find belong to one kind of fit, Hill48 with the uniform field.
- **G is about the error itself**: the error is 0.5 to 1 times G in the median and at most twice as large.
- **It is not valid for incremental fields**, where it misses 5 of 12.
- **The condition on DIC data was missed** for Hill48 with the uniform field: it warns for all three seeds (2.9 to 4.0%), whose errors against the truth are 0.8 to 1.1%. It is silent for `demo` (0.05 to 0.25%) and for `hill_dn` with total fields (0.02 to 0.31%).

## With noise

**Stereo DIC**, largest change of three seeds against all steps, stress in % (first number of each heading for Hill48, second for `demo`):

| | All | about 25 / 14 | 17 / 10 | 13 / 7 | 10 / 6 |
|---|---|---|---|---|---|
| `demo`, 28 steps, uniform | 0 | 0.25 | 0.50 | 0.47 | 0.46 |
| `demo`, total | 0 | 0.10 | 0.18 | 0.20 | 0.31 |
| `demo`, incremental | 0 | 0.34 | 0.23 | 2.27 | 1.92 |
| `hill45`, 50 steps, total | 0 | 0.31 | 0.24 | 0.42 | 0.64 |
| `hill45`, incremental | 0 | 5.6 | 4.1 | 4.2 | 6.8 |
| `hill`, total | 0 | 0.06 | 0.11 | 0.11 | 0.16 |
| `hill`, uniform | 0 | 4.0 | 22 | 2.4 | 25 |

**Many steps with independent noise in every image** (`noise.py`, 68e-6 RMS in F between steps; the stereo DIC has 26e-6). What noise adds to the fit of the exact displacements at the same steps, seeds 1 to 3 in %:

| `demo`, steps | Uniform | Total | Incremental | Total, from the truth |
|---|---|---|---|---|
| 224 | 2.1, 2.8, 3.2 | 2.0, 2.3, 2.3 | 7.2, 3.2, 6.8 | 1.5, 1.8, 1.8 |
| 112 | 1.1, 1.9, 2.3 | 1.0, 1.5, 1.4 | 4.3, 2.7, 5.0 | 0.7, 1.1, 1.0 |
| 56 | 0.5, 1.3, 2.0 | 0.5, 1.0, 0.9 | 1.2, 1.1, 1.5 | 0.8, 0.6, 0.7 |
| 28 | 0.5, 1.4, 1.7 | 0.2, 0.7, 0.6 | 0.4, 0.6, 0.7 | 0.8, 0.6, 0.8 |
| 14 | 0.8, 1.1, 1.6 | 0.1, 0.6, 0.4 | 0.3, 0.6, 0.7 | 0.8, 0.7, 1.0 |

- **Noise is integrated along the path**: between 56 and 224 steps with the same images, its error with total fields grows 2.4 to 4 times. The bias of the smoothing has the opposite sign and hides part of it.
- **`hole` agrees for the noise alone** (total: 1.1 to 1.3% with 192 steps, 0.3 to 0.4 with 20), but the prediction that 192 steps would be worse than 12 was wrong: smoothing at its tight notches errs in the other direction. No limit on the number of steps is proposed from this.
- So a warning can also mean that there are many noisy steps.

## Wrong expectations

Written beforehand and not met: path error falls faster than 1 / N; the steps near first yield matter most; 36 even steps are enough for Hill48 with the uniform field (0.57 to 0.77% instead of below 0.2); 14 steps with noise change less than 0.5% (not for Hill48 with the uniform field); total fields always react less than the uniform one (not on `double`).

## Limits

- Synthetic tests with monotonic loading. Paths which turn more, or unload, need more steps.
- Not done: `yld2000_dn` with noise, incremental fields for several tests together. The finer noisy sets have noise without images.
- References of 50 steps (`yld2000_dn`, `hill-axes`) make their step errors a little too small.

## The check of the command line

`--check-steps` starts the half fits from the fit of all steps, and compares up to the 99th percentile of the plastic strain at that fit. Against `load_steps thin` followed by the command line on the thinned folder, `fe_ludwik_exact` and `fe_ludwik`, all kinds of fields: K within 0.001 MPa. The changes are 0.006 to 0.098%.

**With `--modes N` the two differ**: `thin` copies displacements, so the filter in time sees half of the steps, while `--check-steps` filters all of them and leaves steps out afterwards, to vary the path alone.

## Commands

```sh
export CCX=$HOME/.local/share/vfm-fe/envs/fe/bin/ccx D=data/load_steps
fe() { name=$1; shift; uv run --project scripts/fe scripts/fe/specimen.py --hardening ludwik --e 200000 --nu 0.3 --ramp 1.5 --substeps 1 \
    --threads 3 --output $D/$name --exact $D/${name}_exact --work $D/work/$name "$@"; }
fe demo --y0 174 --k 504 --n 0.51 --width 24 --height 36 --thickness 1.5 --roi 18 --pull 0.8 \
    --cut=-12,2.5,5.5,7 --cut=12,-2.5,4.5,6 --steps 224 --size 0.85 --size-at-cuts 0.45
fe hole --shape hole-notches --y0 300 --k 600 --n 0.2 --pull 0.4 --steps 192 --size 1.0 --size-at-cuts 0.35
fe double --shape double-notch --y0 250 --k 400 --n 0.35 --pull 0.8 --steps 192 --size 1.0 --size-at-cuts 0.4
export CCX=$HOME/.local/share/vfm-fe/umat_hill/ccx
for a in 30 45 60; do fe hill$a --shape deep-notched --clamped --y0 174.3 --k 504.4 --n 0.51 --hill 176.7,190.5,106.3 \
    --angle $((90 - a)) --size 1.0 --size-at-cuts 0.3 --pull 1.5 --steps 200 --pitch 0.14; done
for s in 1 2 3; do for c in demo hole; do
    uv run --project scripts/fe scripts/fe/noise.py --input $D/$c --output $D/${c}_noise$s --seed $s; done; done

run="cargo run --release --example load_steps --"
export RAYON_NUM_THREADS=6
$run steps demo; $run steps hole; $run steps hill45 total incremental; $run steps hill uniform total; $run steps yld2000 total
$run steps double uniform total; $run steps hill-axes uniform total
$run parts demo; $run parts hill45 total incremental
$run noise demo; $run noise demo-fine; $run noise hole-fine uniform total; $run noise hill45 total incremental; $run noise hill uniform total
$run bias demo; $run bias hole
$run rule                                          # from the stored rows of the others
$run thin data/dc04/DN-45-3 <folder>/DN-45-3 even  # half of the load steps, for other programs
```
`demo` is the noisy stereo DIC of the demonstrator in `data/demonstrator_bench_t6` for `noise`, and the new FE run otherwise. The specimen 24 mm wide, made by `run.py` up to commit aa64480; later versions have another specimen ([demonstrator.md](demonstrator.md)).

## Exact F, whole deep-notched sheet, von Mises (2026-12-25)

FE of `scripts/fe` (`deep-notched-tall`, Ludwik 174, 504, 0.51; 25952 points, 50 steps), exact F, large deformation. RMS error of the flow curve, p from 0.001 to 0.1818.

| Load steps | Uniform: Y0, K, n | RMS, % | Total SBVFs: Y0, K, n | RMS, % |
|---|---|---|---|---|
| 50 | 174.198, 504.186, 0.51098 | 0.026 | 174.345, 504.823, 0.51184 | 0.020 |
| 25 (mean of both halves) | 174.436, 503.978, 0.51179 | 0.057 | 174.717, 505.309, 0.51352 | 0.043 |

- Exact FE stress balances the force within 0.13 N RMS of 11827 N, so neither force nor areas are the cause.
- Independent stress update in Python (radial return, ln U linear within a step), uniform field: 1, 2, 4 substeps give 174.198, 504.19, 0.51098 (as the solver); 174.089, 504.20, 0.51057; 174.024, 504.15, 0.51028. RMS 0.026, 0.015, 0.010%. The rest was not traced.
