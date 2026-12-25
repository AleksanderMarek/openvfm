# From displacements to F takes about 10 ms, and memory is now the limit

**Lesson.** A plane fit needs no solution window by window, not even at edges: its slopes come from three weighted sums over the window, and these are separable. With this and SIMD, F and areas of 50 steps take 9.1 ms with a plane fit of width 2.7 on 4 threads, from 58.7 before, and 4.8 ms with the Gaussian, from 34.7. F changes by less than 1e-12. More than 4 threads do not help on the laptop, since F (35 MB) and the displacements (18 MB) do not fit into its cache of 8 MB.

**When it holds**

- Columns and rows of points must be straight. Their spacing may vary. Grids with bent lines and fits of order 2 and above use the slower way.
- `--method quadratic` solves a least squares problem at every point whose window is cut: 177 ms on `image_clean`, against 31 ms for the default in the same run on a busy machine. Removing bending took 66.4 ms instead of 14.3 on 4 threads. Neither has been optimised, and both run once per dataset.
- A program which runs a single identification also pays for fresh memory: 8.9 ms instead of 4.8 with the Gaussian.
- On a Ryzen 9 7950X, 8 threads were faster than 4: 2.18 against 3.35 ms for the 28 steps of the demonstrator.

**Not tried**: handing F to the solver in the order of its blocks, or in single precision.

**Records**: [faster F and areas](../agents/records/raw-displacements.md#faster-f-and-areas), [free edges](../agents/records/free-edges.md#time), [bending](../agents/records/bending.md#time), [Ryzen](../agents/records/demonstrator.md#the-demonstrator-on-a-ryzen-9-7950x-2026-12-24)
