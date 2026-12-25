# The speed came from a better equation, not from the layout of the memory

**In short.** The first version in Rust needed 2.6 s to identify two parameters. The present version needs about 5 ms for the same task. Two changes gave most of this: an equation which is solved in fewer steps, and processor instructions which treat several points at once.

## What we compared

The dataset has 16896 points and 50 load steps. Both times are for the uniform virtual field, which counts every point in proportion to its volume, and for the small strain formulation. The identification started at the parameters which had made the data. From a distant start and with large deformation, the present version needs about 9 ms.

## Where the time went

The solver calculates the stress at each point and in each load step. When a point yields, the solver must find the plastic strain which brings the stress back to the yield surface. This is called the return mapping. It needs the solution of an equation by repeated correction, and almost all of the time was spent there.

## What made it faster

We changed four things. The factors are for the stress calculation with one thread:

| Change | Faster by a factor of |
|---|---|
| The return mapping was written as a different equation, which needs very few corrections | 6.5 |
| Processor instructions (AVX-512) treat 8 points at once | 6.5 |
| The data of neighbouring points lie next to each other in memory | 1.14 |
| The material model is chosen when the program is compiled, not for each point | 1.02 |

We had expected the memory to matter most, but it gave only 14%.

We also tried numbers with half the precision. The calculation was 1.4 to 1.7 times faster. The identification, however, no longer converged from a distant starting point, so we dropped the idea. Half precision at the start and full precision at the end might work. We have not tried it.

## What costs time now

- **The hardening law.** The Ludwik law contains a power, which is slow to calculate. An evaluation with Ludwik hardening takes 3.4 times as long as with linear hardening.
- **The yield criterion.** With linear hardening, the stress calculation for Yld2000-2D takes 6 times as long as for von Mises and 3 times as long as for Hill48.
- **The number of threads.** On the laptop, 8 threads are hardly faster than 4, because the processor gets hot and slows down. On a desktop computer with 16 cores, 16 threads were 10 times faster than one.

The present times of all materials are in [Speed of the solver](../speed.md).

## From displacements to strain

The strain must be calculated only once for each dataset. For 50 load steps this takes about 10 ms with the default, the linear strain fit, which fits a plane to the displacements around each point. It took 59 ms before.

The gain came from a mathematical property of the plane. Its slope follows from three weighted sums over the neighbours, also at the edges of the specimen. These sums can be calculated first along the rows and then along the columns, which is much cheaper than a separate fit for each point. The result is the same.

Two options are slower, because we have not optimised them:

- The quadratic strain fit near edges solves a separate fit at each point whose window is cut by an edge. It takes several times as long as the linear strain fit, and often longer than the identification itself.
- The removal of bending made this step about 5 times slower.

The fast way needs measuring points on straight rows and columns, although their distance may vary. A grid with bent lines uses the slower way. The limit is now the memory: the data do not fit into the fast memory of the laptop's processor, so more than 4 threads do not help there.

## How to compare two versions

- **Run them in turns, with pauses.** When the laptop is hot, the same run takes 10 to 15 ms instead of 7 to 8 ms.
- **Measure again after a change of the compiler.** Rust 1.100.1 made one case 3.4% slower than Rust 1.91.1: SBVFs, the virtual fields which follow the sensitivity of the stress, on one thread. We do not know why. The other cases did not change measurably.
- **For developers**: a closure given to `array::map` or `bool::then` in the code for several points at once is compiled without AVX-512. This once made the update of the virtual fields 5 times slower.

**Records**: [von Mises](../agents/records/von-mises-speed.md), [Ludwik](../agents/records/ludwik-hardening.md), [Hill48](../agents/records/hill48.md#timings), [Yld2000-2D](../agents/records/yld2000.md#timings), [strain from displacements](../agents/records/raw-displacements.md#faster-f-and-areas), [quadratic strain fit](../agents/records/linear-or-quadratic.md#time), [bending](../agents/records/bending.md#time), [desktop computer](../agents/records/demonstrator.md#the-demonstrator-on-a-ryzen-9-7950x-2026-12-24)
