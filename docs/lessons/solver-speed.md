# The gain came from the solver itself, not from the memory layout

**Lesson.** One stress reconstruction of `full_data` (16896 points x 50 steps) fell from 165 ms to 1.24 ms on 4 threads, and an identification with the uniform field from 2.59 s (with the optimiser corrected) to 4.58 ms on 8 threads. On one thread, a new form of the return mapping gave a factor of 6.5 and AVX-512 another 6.5. Contiguous memory gave 1.14 and removing dynamic dispatch 1.02. After that, the hardening law and the yield criterion decide the cost.

**What a material costs**, on one thread:

- A power law is expensive: work and Jacobian take 3.4 times as long with Ludwik as with linear hardening (von Mises).
- Yld2000-2D takes 6.1 times as long as von Mises for the stress and 3.0 times as long as Hill48, with linear hardening. Exponent 8 costs little more than 6.
- A kernel of its own pays. Von Mises with Ludwik is 10 to 20% faster per evaluation than Hill48 with tied yield stresses, and takes half the time for updates of the fields.

**When it holds**

- On the laptop (i5-1135G7), 8 threads gain little over 4 and are sometimes slower, because the processor throttles. On a Ryzen 9 7950X, 16 threads took an identification from 9.65 to 0.95 ms.
- Arithmetic in f32 is 1.4 to 1.7 times faster with an error of 1.9e-4 MPa, but the identification failed its convergence test from (120, 500). Using f32 early and f64 to finish is untested.

**How to measure**

- Compare two versions in alternation and with pauses. Under sustained load the same run took 10 to 15 ms instead of 7 to 8.
- A closure given to `array::map` or `bool::then` in SIMD code is compiled without AVX-512. This made the first update of the fields take 140 ms (later 28.8), and von Mises fits with sensitivity-based fields 8% slower.
- A new compiler can cost speed: Rust 1.100.1 is 3.4% slower than 1.91.1 for total fields on `full_data` with 1 thread. Everything else is within the spread. Why is not known.

**Present times**: [`speed.md`](../speed.md).

**Records**: [von Mises](../agents/records/von-mises-speed.md), [Ludwik](../agents/records/ludwik-hardening.md), [Hill48](../agents/records/hill48.md), [Yld2000-2D](../agents/records/yld2000.md), [Ryzen](../agents/records/demonstrator.md#the-demonstrator-on-a-ryzen-9-7950x-2026-12-24), [Rust 1.100.1](../agents/records/von-mises-speed.md#rust-11001-in-place-of-1911)
