# kafes-hachi: Performance

Part of the documentation of kafes-hachi, whose
[README](https://github.com/etairi/kafes/blob/main/hachi/README.md) gives the overview.

## Method

`benches/hachi.rs` (criterion 0.8) times the rules that pick the choices, commitments, openings and
their verification for multilinear polynomials over 𝔽<sub>*q*<sup>*K*</sup></sub> in 16 and 20
variables, without a tail at the choices of `HachiChoices::derive`, and with the Greyhound tail at
the choices and tail of `GreyhoundTail::derive`:

```sh
cargo bench -p kafes-hachi --bench hachi
```

on one thread (`RAYON_NUM_THREADS=1`) of each of five machines:

| | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs | Intel Xeon Platinum 8481C, a virtual machine with 8 vCPUs | AMD EPYC 9B14, a virtual machine with 8 vCPUs | Arm Neoverse V2 (CPU part 0xd4f), a virtual machine with 8 vCPUs | Ampere Altra, Neoverse N1 (CPU part 0xd0c), a virtual machine with 8 vCPUs |
| instructions | AVX2, FMA | AVX-512 with IFMA | AVX-512 with IFMA | NEON, SHA3, SVE2 | NEON |
| system | Linux 7.0 | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) |
| compiler | rustc 1.100.0 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 |
| core | 62, kept free of the machine's other jobs (a load average of about 240 on the others) | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle |

On x86-64 the build is for x86-64-v3 (`.cargo/config.toml`), the release profile (fat LTO, one
codegen unit), and on AArch64 for the target's baseline. A value is the median of criterion's 10
samples (its estimate in `estimates.json`). The polynomials and points are uniform from a fixed
seed, the context and the seeds are fixed bytes, and Greyhound's matrices come from 32 zero bytes.
The openings of the Sapphire Rapids and the Genoa were measured again, on new virtual machines with
the same processors and vCPUs, once the lanes of IFMA were aligned to cache lines (before, their
buffers' alignment followed the heap, and the samples of one opening spread over 27%), and their
other rows are from the first machines: two such machines can differ by a few percent (version
0.2.0's openings took 0.5 to 6% longer on the second Genoa than on the first, and within 1.5% of the
first on the second Sapphire Rapids).

The sumcheck's rounds over the pairs of a row run several pairs at a time (`kafes_math::lanes`):
with AVX-512 IFMA on the Sapphire Rapids and the Genoa, which admits every modulus here, in doubles
with AVX2 on the EPYC Milan and with NEON on the two AArch64 processors. The products in
*R*<sub>*q*</sub> take the transforms of kafes-math in the processor's widest instructions, and the
tail's LaBRADOR proof jali's AVX-512 kernels where present.

## Results

The choices and the sizes of commitments and proofs, the same on every machine (the bench prints
them). Without a tail, at the choices of `HachiChoices::derive`:

| level | *q* | *K* | variables | *d*, *b*, ω, *n*<sub>A</sub> | iterations | commitment | proof |
|---|---|---|---|---|---|---|---|
| 128 | 2<sup>32</sup> − 99 | 8 | 16 | 256, 16, 24, 6 | 1 | 1,032 B | 540,880 B |
| 128 | 2<sup>32</sup> − 99 | 8 | 20 | 256, 16, 24, 6 | 1 | 1,032 B | 2,115,088 B |
| 128 | 2<sup>48</sup> − 59 | 4 | 16 | 128, 4, 31, 6 | 1 | 776 B | 531,200 B |
| 128 | 2<sup>48</sup> − 59 | 4 | 20 | 128, 16, 31, 6 | 2 | 776 B | 1,074,960 B |
| 100 | 2<sup>32</sup> − 99 | 4 | 16 | 256, 32, 17, 4 | 1 | 1,032 B | 342,064 B |
| 100 | 2<sup>32</sup> − 99 | 4 | 20 | 256, 4, 18, 3 | 2 | 1,032 B | 1,061,288 B |

With the Greyhound tail, at the choices and tail of `GreyhoundTail::derive`, whose commitments
differ from the ones above where the choices do (the last column compares the proofs):

| level | *q* | *K* | variables | *d*, *b*, ω, *n*<sub>A</sub> | iterations, last table | commitment | proof | times smaller |
|---|---|---|---|---|---|---|---|---|
| 128 | 2<sup>32</sup> − 99 | 8 | 16 | 256, 8, 23, 4 | 1, 2<sup>21</sup> | 1,032 B | 82,336 B | 6.6 |
| 128 | 2<sup>32</sup> − 99 | 8 | 20 | 256, 8, 24, 4 | 1, 2<sup>23</sup> | 1,032 B | 87,560 B | 24.2 |
| 128 | 2<sup>48</sup> − 59 | 4 | 16 | 128, 4, 31, 6 | 1, 2<sup>21</sup> | 776 B | 80,248 B | 6.6 |
| 128 | 2<sup>48</sup> − 59 | 4 | 20 | 128, 8, 31, 6 | 1, 2<sup>23</sup> | 776 B | 85,824 B | 12.5 |
| 100 | 2<sup>32</sup> − 99 | 4 | 16 | 128, 4, 22, 6 | 1, 2<sup>21</sup> | 520 B | 66,440 B | 5.1 |
| 100 | 2<sup>32</sup> − 99 | 4 | 20 | 256, 8, 18, 4 | 1, 2<sup>22</sup> | 1,032 B | 72,472 B | 14.6 |

On every machine the tests also find the pinned digests of commitments and proofs at fixed inputs
(`tests/pcs.rs` and the other suites), the same bytes, and the sumcheck's lanes of every width, with
each instruction set of the machine, give the sums of the pairs one by one (`sumcheck::tests`).

**Proving:**

| prove | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 2.901 s | 2.244 s | 2.925 s | 3.222 s | 6.199 s |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 11.62 s | 9.056 s | 11.84 s | 12.95 s | 24.91 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 771.2 ms | 545.7 ms | 459.8 ms | 698.8 ms | 1.336 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 7.655 s | 4.647 s | 3.865 s | 7.606 s | 13.92 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 1.175 s | 634.1 ms | 558.5 ms | 1.297 s | 2.313 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 4.201 s | 3.116 s | 2.486 s | 3.848 s | 7.248 s |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables, with the tail | 3.346 s | 1.937 s | 1.847 s | 3.233 s | 6.509 s |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables, with the tail | 10.28 s | 6.576 s | 6.316 s | 9.760 s | 19.78 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables, with the tail | 1.923 s | 969.0 ms | 844.9 ms | 1.961 s | 3.998 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, with the tail | 5.824 s | 3.247 s | 2.890 s | 5.601 s | 11.34 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables, with the tail | 1.423 s | 711.3 ms | 638.1 ms | 1.421 s | 2.897 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables, with the tail | 2.842 s | 1.613 s | 1.404 s | 2.774 s | 5.567 s |

**Verifying:**

| verify | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 278.9 ms | 196.5 ms | 145.2 ms | 265.2 ms | 505.5 ms |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 946.4 ms | 718.2 ms | 512.8 ms | 937.8 ms | 1.801 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 313.4 ms | 232.0 ms | 169.8 ms | 306.4 ms | 578.5 ms |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 431.8 ms | 287.9 ms | 226.6 ms | 403.9 ms | 799.9 ms |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 72.80 ms | 46.44 ms | 35.42 ms | 67.72 ms | 131.3 ms |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 362.8 ms | 246.9 ms | 194.7 ms | 342.2 ms | 681.3 ms |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables, with the tail | 797.9 ms | 376.0 ms | 335.3 ms | 776.9 ms | 1.463 s |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables, with the tail | 1.523 s | 717.0 ms | 667.4 ms | 1.498 s | 2.775 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables, with the tail | 726.3 ms | 351.0 ms | 313.5 ms | 693.2 ms | 1.402 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, with the tail | 1.375 s | 654.9 ms | 590.7 ms | 1.344 s | 2.674 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables, with the tail | 515.4 ms | 227.5 ms | 198.6 ms | 501.4 ms | 996.2 ms |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables, with the tail | 726.4 ms | 332.4 ms | 291.0 ms | 720.5 ms | 1.388 s |

**Committing:**

| commit | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 119.7 ms | 86.42 ms | 62.86 ms | 122.7 ms | 225.3 ms |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 1.373 s | 1.105 s | 830.1 ms | 1.500 s | 2.747 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 184.8 ms | 148.9 ms | 101.5 ms | 191.7 ms | 348.1 ms |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 1.131 s | 974.3 ms | 634.2 ms | 1.174 s | 2.167 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 46.35 ms | 33.21 ms | 22.90 ms | 47.60 ms | 87.18 ms |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 567.6 ms | 497.5 ms | 318.4 ms | 634.0 ms | 1.130 s |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables, with the tail | 82.41 ms | 61.56 ms | 46.07 ms | 88.50 ms | 160.6 ms |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables, with the tail | 870.4 ms | 753.7 ms | 515.7 ms | 945.4 ms | 1.707 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables, with the tail | 185.5 ms | 148.5 ms | 101.0 ms | 190.4 ms | 350.6 ms |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, with the tail | 1.487 s | 1.284 s | 851.5 ms | 1.552 s | 2.886 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables, with the tail | 89.57 ms | 66.77 ms | 47.10 ms | 89.15 ms | 163.0 ms |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables, with the tail | 453.4 ms | 393.8 ms | 257.9 ms | 501.9 ms | 896.4 ms |

**The rules** (`HachiChoices::derive`, and `GreyhoundTail::derive` with the tail's matrices), once
per size and modulus, which stored choices skip:

| the rule | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 155.8 ms | 120.7 ms | 105.9 ms | 115.7 ms | 202.0 ms |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables | 135.2 ms | 104.0 ms | 91.62 ms | 100.2 ms | 179.1 ms |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 182.8 ms | 143.3 ms | 124.5 ms | 135.0 ms | 241.1 ms |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables | 173.4 ms | 134.7 ms | 117.4 ms | 127.6 ms | 232.0 ms |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 155.8 ms | 121.3 ms | 106.3 ms | 115.0 ms | 205.4 ms |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 147.3 ms | 115.4 ms | 101.2 ms | 110.1 ms | 201.1 ms |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables, with the tail | 3.640 s | 2.602 s | 2.346 s | 2.197 s | 3.524 s |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 20 variables, with the tail | 3.462 s | 2.496 s | 2.265 s | 2.106 s | 3.371 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables, with the tail | 3.241 s | 2.356 s | 2.109 s | 2.002 s | 3.267 s |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 20 variables, with the tail | 3.172 s | 2.284 s | 2.049 s | 1.949 s | 3.176 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables, with the tail | 2.858 s | 2.052 s | 1.860 s | 1.740 s | 2.851 s |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables, with the tail | 2.729 s | 1.945 s | 1.760 s | 1.643 s | 2.688 s |

**What the tail changes.** It makes the proofs 5.1 to 24 times smaller, the more so for larger
polynomials, whose iterations stop near the same table size without a tail (`docs/parameters.md`).
At 2<sup>20</sup> variables proving takes less time with the tail on every machine, 0.52 to 0.88
times the time without it. At 2<sup>16</sup> variables it takes more at 48 bits and at 100 bits,
1.10 to 2.99 times, and at *K* = 8 less on the Xeon Sapphire Rapids and EPYC Genoa (0.86, 0.63
times), about the same on the Neoverse V2, more on the EPYC Milan and Neoverse N1. Verification
takes 1.00 to 7.6 times as long with the tail: it adds Greyhound's verifier, whose time is mostly
jali's LaBRADOR verification (kafes-greyhound's `docs/performance.md`).

**128 bits at a 32-bit modulus.** *K* = 8 costs the most without a tail: proving 2<sup>20</sup>
variables takes 11.62 s on the EPYC Milan and 11.84 s on the Genoa, and the proof is 2.1 MB. With
the tail, which takes *K* = 8 from kafes-greyhound 0.2.1, it takes 10.28 s and 6.32 s, and the proof
is 88 KB. A 48-bit modulus with *K* = 4 proves the same size in 5.82 s and 2.89 s, with a proof of
86 KB.

No build for baseline x86-64 was measured here. The sumcheck's lanes and the products of kafes-math
choose their instructions at run time, and kafes-math's products run as fast in such a build (its
`docs/performance.md`), but in such a build jali's LaBRADOR, in the tail, proves half as fast on a
processor without AVX-512 (kafes-greyhound's `docs/performance.md`).

## Against version 0.2.0

A profiling driver of the openings (16 and 20 variables, without a tail), built from version 0.2.0
and from this version with the same flags (x86-64-v3 on x86-64, the baseline on AArch64), one thread
pinned to a core, the faster of two runs each, on each machine:

| prove, one thread | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 16 variables | 2.41 s → 1.21 s, 2.0× | 1.58 s → 634 ms, 2.5× | 1.57 s → 572 ms, 2.8× | 1.55 s → 1.30 s, 1.2× | 3.87 s → 2.35 s, 1.6× |
| 128 bits, 2<sup>32</sup> − 99, *K* = 8, 16 variables | 7.04 s → 2.95 s, 2.4× | 5.65 s → 2.24 s, 2.5× | 4.94 s → 2.95 s, 1.7× | 4.49 s → 3.23 s, 1.4× | 8.21 s → 6.19 s, 1.3× |
| 128 bits, 2<sup>48</sup> − 59, *K* = 4, 16 variables | 1.02 s → 814 ms, 1.2× | 718 ms → 557 ms, 1.3× | 652 ms → 473 ms, 1.4× | 868 ms → 704 ms, 1.2× | 1.58 s → 1.34 s, 1.2× |
| 100 bits, 2<sup>32</sup> − 99, *K* = 4, 20 variables | 5.70 s → 4.44 s, 1.3× | 4.18 s → 3.17 s, 1.3× | 3.80 s → 2.59 s, 1.5× | 4.55 s → 3.92 s, 1.2× | 8.77 s → 7.25 s, 1.2× |

Openings take 1.2 to 2.8 times less time. In version 0.2.0, profiled with `perf` on one thread of
the EPYC Milan, the sumcheck took about two thirds of the time at 32 bits (*K* = 8, and 100 bits at
16 variables, whose base is 32) and a quarter at 48 bits, where the products in *R*<sub>*q*</sub>
took more. The gains follow these shares. At 32 bits and 16 variables they are smallest on the two
AArch64 processors, whose NEON registers hold two doubles, against four with AVX2 and eight with
AVX-512 (a likely reason, not profiled there). Version 0.2.0 ran the sumcheck one pair at a time in
Montgomery's form with 128-bit products.

The setup, the rule and the matrices (`HachiPcs::new`), on core 62 of the EPYC Milan, the faster of
two runs each, at the three settings with 16 and 20 variables: without the tail 1.44 s to 2.27 s in
version 0.2.0 and 138 ms to 190 ms now, 8.5 to 12.6 times less, since the candidates' rings share
their multiplication plans (kafes-math), whose tables version 0.2.0 made per candidate with a
modular power per entry. With the tail 5.08 s to 7.31 s and 2.81 s to 3.72 s, 1.6 to 2.2 times less:
most of that rule prices the candidates with Greyhound's sizes, whose rule runs jali's planner,
unchanged.

## Threads

On a Genoa with 16 vCPUs (AMD EPYC 9B14, 8 cores with two threads each), the profiling driver at
20 variables, the second of two runs, with `RAYON_NUM_THREADS` threads:

| 2<sup>20</sup> coefficients | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|---|
| prove, 100 bits, 2<sup>32</sup> − 99, *K* = 4 | 2.48 s | 1.28 s | 724 ms | 524 ms | 586 ms |
| verify | 203 ms | 118 ms | 78 ms | 64 ms | 65 ms |
| prove, 128 bits, 2<sup>32</sup> − 99, *K* = 8 | 11.81 s | 6.20 s | 3.01 s | 1.56 s | 1.38 s |
| verify | 556 ms | 298 ms | 169 ms | 112 ms | 126 ms |
| prove, 100 bits, 2<sup>32</sup> − 99, *K* = 4, with the tail | 1.43 s | 853 ms | 559 ms | 416 ms | 416 ms |
| verify | 316 ms | 238 ms | 195 ms | 180 ms | 184 ms |
| prove, 128 bits, 2<sup>48</sup> − 59, *K* = 4, with the tail | 2.90 s | 1.67 s | 1.08 s | 807 ms | 784 ms |
| verify | 597 ms | 435 ms | 351 ms | 312 ms | 313 ms |

Without the tail, proving at *K* = 8 takes 7.6 times less time on 8 threads than on one, and 8.5
times less on 16, the cores' second threads included. At *K* = 4 it takes 4.7 times less on 8
threads, and more on 16 (586 ms against 524 ms). With the tail, whose LaBRADOR proof divides its
work less (`kafes-greyhound`'s `docs/performance.md`), proving takes 3.4 times less on 8 threads.
