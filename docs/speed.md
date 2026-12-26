# Speed of the solver

This page gives the present calculation times. The lesson [on speed](lessons/solver-speed.md) explains what makes the solver fast.

## In short

A complete identification of two parameters with the uniform virtual field takes about 9 ms on a laptop. The dataset has 16896 points and 50 load steps. With sensitivity-based virtual fields (SBVFs), it takes about 50 ms. Materials with more parameters, a power law for hardening or a more complex yield criterion take longer.

## How to read the tables

An identification repeats two calculations until the parameters no longer change, so the tables list their times. The first column of times is for comparison:

- **Stress**: the stress at every point and in every load step, for one set of parameters. An identification does not need it separately.
- **Work and derivatives**: the internal virtual work, and how it changes with each parameter. This contains the stress calculation. The optimiser needs it in every iteration.
- **Update of SBVFs**: the calculation of new virtual fields for all parameters. It happens a few times in an identification with SBVFs, and never with the uniform virtual field.

Each cell has two numbers in milliseconds, the shortest and the median time of repeated runs. The time to read files and to prepare the data is not included. All times are for large deformation.

The computer is a laptop with an i5-1135G7 processor, which has 4 cores, 8 threads and AVX-512. Other programs were running during some measurements. Differences of a few percent between rows from different records therefore mean nothing.

## Times for each material

Dataset `full_data`, measured on 2026-12-23. The last column shows the record and the command which made the row.

| Model | Stress, 1 thread | 4 threads | Work and derivatives, 1 thread | 4 threads | Update of SBVFs, 1 thread | 4 threads | Record |
|---|---|---|---|---|---|---|---|
| Von Mises, linear | 3.22 / 3.45 | 1.26 / 1.33 | 6.99 / 7.21 | 1.98 / 2.33 | 28.2 / 28.4 | 9.51 / 9.82 | [Y](agents/records/yld2000.md#timings) |
| Von Mises, Swift | 13.7 / 13.8 | 3.85 / 4.21 | 18.5 / 18.7 | 5.45 / 5.74 | 75.4 / 76.4 | 23.0 / 24.6 | [L](agents/records/ludwik-hardening.md#design) |
| Von Mises, Ludwik | 15.4 / 15.5 | 4.54 / 4.81 | 20.7 / 20.8 | 6.24 / 6.52 | 82.5 / 83.4 | 25.8 / 27.0 | [L](agents/records/ludwik-hardening.md#design) |
| Hill48, linear | 6.49 / 6.6 | 1.85 / 2.2 | 14.3 / 14.6 | 3.87 / 4.5 | 79.7 / 79.9 | 30.7 / 33.5 | [Y](agents/records/yld2000.md#timings) |
| Hill48, Swift | 15.6 / 15.6 | 4.85 / 5.01 | 23.6 / 23.8 | 8.97 / 9.27 | 156 / 156 | 61.2 / 62.5 | [H](agents/records/hill48.md#timings) |
| Hill48, Ludwik | 17.3 / 17.4 | 5.02 / 5.32 | 25.5 / 25.7 | 7.62 / 8.13 | 169 / 170 | 52.7 / 54.9 | [Y](agents/records/yld2000.md#timings) |
| Yld2000-2D, a = 6, linear | 19.7 / 19.9 | 5.26 / 6.22 | 37.6 / 37.8 | 11.2 / 12 | 267 / 269 | 85.6 / 88.3 | [Y](agents/records/yld2000.md#timings) |
| Yld2000-2D, a = 6, Ludwik | 26.5 / 26.7 | 8.38 / 10.4 | 46.9 / 47.2 | 13.9 / 15.3 | 367 / 368 | 120 / 123 | [Y](agents/records/yld2000.md#timings) |
| Yld2000-2D, a = 8, Ludwik | 27.7 / 27.8 | 7.67 / 8.64 | 47.3 / 47.6 | 14.4 / 15 | 374 / 378 | 122 / 123 | [Y](agents/records/yld2000.md#timings) |

In the rows for Yld2000-2D, `a` is the exponent of the yield criterion.

Voce hardening was added later and measured on 2026-12-24 with a newer compiler, Rust 1.100.1 ([record](agents/records/voce-hardening.md#time)). We did not measure its update of SBVFs.

| Model | Stress, 1 thread | 4 threads | Work and derivatives, 1 thread | 4 threads |
|---|---|---|---|---|
| Von Mises, Voce | 11.50 / 11.81 | 3.39 / 3.73 | 16.39 / 16.88 | 5.11 / 5.41 |
| Hill48, Voce | 13.22 / 13.61 | 4.16 / 4.37 | 22.01 / 22.42 | 6.86 / 7.24 |
| Yld2000-2D, a = 6, Voce | 22.81 / 23.35 | 7.28 / 7.97 | 42.02 / 42.75 | 13.01 / 14.14 |

## Times for a complete identification

These times are for `full_data` with von Mises and linear hardening, from the starting point Y0 = 120 MPa and H = 500 MPa ([record](agents/records/hill48.md#timings)). Tables for other materials are in the records.

| Virtual fields | 1 thread | 8 threads |
|---|---|---|
| Uniform virtual field | 35.0 / 35.5 | 8.60 / 9.07 |
| Total SBVFs, the default kind | 166 / 170 | 51.1 / 52.6 |
| Incremental SBVFs | 348 / 351 | 106 / 109 |

### Three anisotropic tests with noise

Here we fitted Yld2000-2D with Ludwik hardening to three tests together, with total SBVFs. The model has 10 free parameters. The tests are simulated, with pulls at 30, 45 and 60 degrees to the rolling direction and with realistic DIC noise. Each has 26347 points and 50 load steps. The program started from the deformation gradient.

The computer is a desktop with a Ryzen 9 7950X processor, which has 16 cores, 32 threads and AVX-512. These times therefore cannot be compared with the laptop times above. We measured them on 2026-12-25 with 32 threads, seven times for the first row.

| Part | Time |
|---|---|
| One identification, from one starting point | 1.43 / 1.44 s |
| The same with one thread (three runs) | 16.23 / 16.23 s |
| Six starting points, one run | 1.3 to 2.0 s each, 9.8 s together |

Reading the files and preparing the data took less than 0.2 s. Several starting points are not part of an identification. They only show whether the result depends on the start ([record](agents/records/sensitivity-fields.md#final-data-of-the-public-dataset)).

## Other times

- **From displacements to strain**: 9.1 / 9.5 ms for 50 load steps on 4 threads. This is for the linear strain fit, which fits a plane to the displacements around each point, with sigma = 2.7 ([record](agents/records/raw-displacements.md#faster-f-and-areas)). It is needed once for each dataset. The removal of bending and the quadratic strain fit take [several times as long](lessons/solver-speed.md#from-displacements-to-strain).
- **A newer compiler**: after the first table was made, we changed to Rust 1.100.1. It is 3.4% slower for SBVFs on `full_data` with one thread. The other cases did not change measurably ([record](agents/records/von-mises-speed.md#rust-11001-in-place-of-1911)). We did not measure the first table again.
- **A faster computer**: times on a Ryzen 9 7950X with 16 cores are in the [record of the demonstrator](agents/records/demonstrator.md#the-demonstrator-on-a-ryzen-9-7950x-2026-12-24).

## How to measure again

The letters are those of the last column of the first table:

```sh
cargo run --release --example yld2000 -- bench                                  # Y
cargo run --release --example hill48 -- bench                                   # H
cargo test --release --test voce study_timings -- --ignored --nocapture         # L, on a made-up specimen
cargo run --release -- full_data --fields total --threads 8 --repeats 20        # a whole identification
```

1. Build in release mode and repeat each run.
2. Report the shortest and the median time, and the time for reading files separately.
3. Add the result to the [records](agents/records/README.md). If it replaces a value of this page, change it here, too.
