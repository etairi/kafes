# kafes-akita: Performance

Part of the documentation of kafes-akita, whose
[README](https://github.com/etairi/kafes/blob/main/akita/README.md) gives the overview.

## Method

`benches/akita.rs` (criterion 0.8) times the commitment, the proof and its verification at the
four presets of `Schedule::preset` (100 bits), for polynomials of 2<sup>16</sup>, 2<sup>20</sup>,
2<sup>22</sup> and 2<sup>24</sup> evaluations. It is built with
`cargo bench -p kafes-akita --bench akita --no-run`, from this version and from 0.1.0, and run on
one thread of each of five machines, on the EPYC Milan as

```sh
RAYON_NUM_THREADS=1 taskset -c 62 nice -n 19 <the bench binary> --bench
```

and on the others pinned to vCPU 3 (`taskset -c 3`), 0.1.0 at 2<sup>16</sup> and 2<sup>20</sup>
only (`--bench '/(16|20)$'`):

| | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs | Intel Xeon Platinum 8481C, a virtual machine with 8 vCPUs | AMD EPYC 9B14, a virtual machine with 8 vCPUs | Arm Neoverse V2 (CPU part 0xd4f), a virtual machine with 8 vCPUs | Ampere Altra, Neoverse N1 (CPU part 0xd0c), a virtual machine with 8 vCPUs |
| instructions | AVX2, FMA (no AVX-512) | AVX-512 with IFMA | AVX-512 with IFMA | NEON, SHA3, SVE2 | NEON |
| system | Linux 7.0 (Ubuntu 24.04) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) |
| compiler | rustc 1.100.0 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 |
| core | 62, pinned, at nice 19, with the machine's other jobs on other cores (a load average of about 240) | vCPU 3, the others idle | vCPU 3, the others idle | vCPU 3, the others idle | vCPU 3, the others idle |

On x86-64 the build is for x86-64-v3 (`.cargo/config.toml`) and on AArch64 for the target's
baseline, with the release profile (fat LTO, one codegen unit) and the default features. The
products in the rings take kafes-math's transforms, and the crate's own kernels (below) run in
`kafes_simd::vectorize`. Both are compiled for several instruction sets and chosen at run time:
AVX2 with FMA on the EPYC Milan, AVX-512 on the Sapphire Rapids and the Genoa, and the build's
code, which has NEON, on the Neoverse cores (the bench prints the transforms' choice, `avx2+fma`,
`avx512` or `neon`).

The evaluations and the point are uniform from a fixed seed, and the matrices come from 32 zero
bytes. The setup (`Akita::new`, the expansion of the matrices) is not timed. Each proof of the
bench is verified once before the measurements. A value is criterion's median of its 10 samples
(the median in its `estimates.json`), and where a version ran several times, the mean of its
medians. The reference and this version ran in turn (A, B, A, B) on every machine, and so did
0.1.0 and this version on the four machines other than the EPYC Milan. There 0.1.0 ran first at
every preset and once more at each size later on, and this version five times at every preset
after the last change. The EPYC Milan ran other jobs on its other cores throughout, with a load
average of about 240, so its values are those of a loaded machine, and they moved by up to 10%
from one run to the next (below).

## Results

On every machine the commitments take 128 bytes and the proofs 71,987, 75,300, 78,020 and
78,916 bytes at 2<sup>16</sup>, 2<sup>20</sup>, 2<sup>22</sup> and 2<sup>24</sup> evaluations
(3, 4, 5 and 5 folds), the bytes of 0.1.0, and the tests find the digests that 0.1.0 pinned
(`tests/pinned.rs`) with one thread and with several (three and eight, and eight and thirteen on
the EPYC Milan), without the feature `parallel` and with `KAFES_SCALAR` set.

On the EPYC Milan, 0.1.0 → this version (the factor of the means):

| *N* | folds | commit | prove | verify |
|---|---|---|---|---|
| 2<sup>16</sup> | 3 | 13.50 ms → 4.688 ms (2.9×) | 3.482 s → 315.4 ms (11×) | 165.3 ms → 6.484 ms (25×) |
| 2<sup>20</sup> | 4 | 187.0 ms → 59.45 ms (3.1×) | 8.914 s → 809.5 ms (11×) | 528.2 ms → 11.72 ms (45×) |
| 2<sup>22</sup> | 5 | 2.113 s → 780.7 ms (2.7×) | 22.58 s → 2.304 s (9.8×) | 1.808 s → 21.39 ms (85×) |
| 2<sup>24</sup> | 5 | 7.306 s → 3.220 s (2.3×) | 44.24 s → 4.589 s (9.6×) | 3.526 s → 26.80 ms (132×) |

On the other machines, 0.1.0 → the version before the last two changes of this one (the
matrices at α with AVX2 at most, and the matrices of the commitments kept in the transform
domain), the first run of each:

| | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|
| commit, 2<sup>16</sup> | 11.58 ms → 5.738 ms (2.0×) | 8.027 ms → 3.819 ms (2.1×) | 12.96 ms → 6.165 ms (2.1×) | 24.06 ms → 11.42 ms (2.1×) |
| commit, 2<sup>20</sup> | 162.8 ms → 67.85 ms (2.4×) | 109.5 ms → 43.96 ms (2.5×) | 185.1 ms → 68.03 ms (2.7×) | 346.6 ms → 134.2 ms (2.6×) |
| prove, 2<sup>16</sup> | 2.551 s → 228.6 ms (11×) | 2.293 s → 179.4 ms (13×) | 2.234 s → 345.2 ms (6.5×) | 5.273 s → 780.6 ms (6.8×) |
| prove, 2<sup>20</sup> | 6.431 s → 576.0 ms (11×) | 5.819 s → 427.7 ms (14×) | 5.747 s → 866.2 ms (6.6×) | 13.60 s → 1.967 s (6.9×) |
| verify, 2<sup>16</sup> | 103.5 ms → 5.236 ms (20×) | 93.78 ms → 4.349 ms (22×) | 89.05 ms → 6.741 ms (13×) | 221.3 ms → 12.42 ms (18×) |
| verify, 2<sup>20</sup> | 348.0 ms → 9.585 ms (36×) | 303.9 ms → 8.134 ms (37×) | 290.8 ms → 12.79 ms (23×) | 722.2 ms → 25.34 ms (28×) |

The second run of each version came within 0.15 to 2.6% of the first for 0.1.0 and within 1.3
to 4.6% for this version, at every benchmark of every machine.

**What the times show.** The presets minimize the proof, not the time. On the EPYC Milan proving
gains 9.6 to 11 times, and at 2<sup>16</sup> and 2<sup>20</sup> on the other machines 11 to 14
times with AVX-512 and 6.5 to 6.9 times on the Neoverse cores, whose kernels are the build's code.
Committing gains 2.3 to 3.1 times on the EPYC Milan, and 2.0 to 2.7 times on the others before the
matrices were kept in the transform domain, which made the commitments 12 to 34% faster at
2<sup>16</sup> and 2<sup>20</sup> in two pairs of runs on the EPYC Milan (at 2<sup>22</sup> and
2<sup>24</sup> the two pairs disagree, by 17% and 0% faster against 10% and 8% slower, within the
machine's spread). Verifying gains the most, 25 to 132 times on the EPYC Milan, where it takes 21.4
and 26.8 ms at 2<sup>22</sup> and 2<sup>24</sup>: 0.1.0 built the tables of the weights,
2<sup>μ′</sup> entries of *E* for each fold, and bound them. The paper reports 0.039 s to commit,
0.510 s to open and 6.1 ms to verify at 2<sup>22</sup> coefficients on one thread of an AMD Ryzen 9
9950X with AVX-512 (its Table 5), with its own presets, against which the next section compares.

**Run to run.** On the EPYC Milan the least and the largest of this version's five medians of a
benchmark differ by 12 to 34%, and 0.1.0's two runs by up to 24% (a verification at
2<sup>20</sup> took 471.3 and 585.1 ms, and its release measured 590.8 ms). One run of this
version with `KAFES_SCALAR` set came out 16 to 21% faster at 2<sup>16</sup> than the runs around
it, and two more pairs of runs with and without it differed by at most 1.7%: a single run on this
machine can be that far off, and the tables take the means of several. On the other machines the
runs of each version came within 0.15 to 4.6% of each other.

## Against the reference implementation

**How the two ran.** The reference is the paper's implementation at commit c0cb822f
(Apache-2.0 OR MIT), its `examples/profile` in the mode `dense_fp32`, the same field and
extension of degree 4, built as its workspace builds it (rustc 1.95.0 from its toolchain file, its
default features `parallel` and `transcript-blake2b`, the release profile) with
`-C target-cpu=x86-64-v3` on x86-64, as kafes-akita is, and run on one thread:

```sh
AKITA_MODE=dense_fp32 AKITA_NUM_VARS=<v> AKITA_PROFILE_PROVE_THREADS=1 RAYON_NUM_THREADS=1 \
AKITA_PROFILE_TRACE=0 AKITA_PROFILE_LOG=error taskset -c 62 nice -n 19 <its profile example>
```

Its catalog of fp32 dense schedules has rows at 2<sup>20</sup>, 2<sup>26</sup>, 2<sup>28</sup> and
2<sup>30</sup> evaluations, and its own planner (`gen_schedule_artifacts`, with the keys of
2<sup>16</sup>, 2<sup>22</sup> and 2<sup>24</sup> added to `FP32_DENSE_KEYS`) gave the rows of
the other three sizes, the existing rows unchanged. The profile commits, proves and verifies once.
A patch for the measurement, not part of either crate, repeats the commitment and the proof
`AKITA_REPEAT` times after them, warm as criterion's samples are, and the verification on one
thread as many times: 10 times, 6 at 2<sup>24</sup>, and a value is the median of the repetitions
of all rounds. kafes-akita's values are criterion's medians as above, the mean of the rounds. On
each machine the two ran in turn, the reference, kafes-akita, the reference, kafes-akita (three
rounds on the EPYC Milan, two on the others, there pinned to vCPU 3 without nice). On the EPYC
Milan the rest of the machine ran other jobs throughout (a load average of about 240), so the
values there are those of a loaded machine.

In each table the factor after a value of kafes-akita is how many times faster than the
reference it is, or how many times slower. On the EPYC Milan:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 9.040 ms | 4.921 ms (1.84×) | 990.7 ms | 333.5 ms (2.97×) | 9.005 ms | 6.746 ms (1.33×) |
| 2<sup>20</sup> | 69.22 ms | 61.86 ms (1.12×) | 1.841 s | 838.9 ms (2.19×) | 13.74 ms | 12.08 ms (1.14×) |
| 2<sup>22</sup> | 239.2 ms | 814.8 ms (3.41× slower) | 2.605 s | 2.357 s (1.11×) | 15.12 ms | 22.11 ms (1.46× slower) |
| 2<sup>24</sup> | 901.6 ms | 3.272 s (3.63× slower) | 3.984 s | 4.697 s (1.18× slower) | 18.19 ms | 27.21 ms (1.50× slower) |

On the Xeon Sapphire Rapids:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 7.119 ms | 4.717 ms (1.51×) | 679.9 ms | 219.3 ms (3.10×) | 6.469 ms | 5.306 ms (1.22×) |
| 2<sup>20</sup> | 53.93 ms | 58.12 ms (1.08× slower) | 1.293 s | 560.7 ms (2.31×) | 10.13 ms | 9.320 ms (1.09×) |
| 2<sup>22</sup> | 185.9 ms | 605.7 ms (3.26× slower) | 1.817 s | 1.490 s (1.22×) | 11.09 ms | 17.18 ms (1.55× slower) |
| 2<sup>24</sup> | 690.6 ms | 2.524 s (3.65× slower) | 2.795 s | 2.825 s (1.01× slower) | 12.86 ms | 22.18 ms (1.72× slower) |

On the EPYC Genoa:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 6.260 ms | 2.931 ms (2.14×) | 701.0 ms | 176.0 ms (3.98×) | 6.042 ms | 4.265 ms (1.42×) |
| 2<sup>20</sup> | 46.26 ms | 35.49 ms (1.30×) | 1.338 s | 405.2 ms (3.30×) | 9.617 ms | 7.793 ms (1.23×) |
| 2<sup>22</sup> | 157.7 ms | 404.4 ms (2.56× slower) | 1.890 s | 1.068 s (1.77×) | 10.59 ms | 14.24 ms (1.34× slower) |
| 2<sup>24</sup> | 585.3 ms | 1.606 s (2.74× slower) | 2.913 s | 2.049 s (1.42×) | 12.57 ms | 17.56 ms (1.40× slower) |

On the Neoverse V2:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 4.614 ms | 4.879 ms (1.06× slower) | 699.5 ms | 351.7 ms (1.99×) | 5.541 ms | 6.832 ms (1.23× slower) |
| 2<sup>20</sup> | 34.49 ms | 62.28 ms (1.81× slower) | 1.324 s | 868.5 ms (1.52×) | 8.695 ms | 12.95 ms (1.49× slower) |
| 2<sup>22</sup> | 118.7 ms | 633.7 ms (5.34× slower) | 1.849 s | 2.123 s (1.15× slower) | 9.489 ms | 24.79 ms (2.61× slower) |
| 2<sup>24</sup> | 435.7 ms | 2.487 s (5.71× slower) | 2.816 s | 3.894 s (1.38× slower) | 11.21 ms | 33.04 ms (2.95× slower) |

On the Neoverse N1:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 8.323 ms | 9.489 ms (1.14× slower) | 1.261 s | 772.6 ms (1.63×) | 9.249 ms | 12.50 ms (1.35× slower) |
| 2<sup>20</sup> | 68.11 ms | 120.2 ms (1.77× slower) | 2.413 s | 1.933 s (1.25×) | 14.34 ms | 25.53 ms (1.78× slower) |
| 2<sup>22</sup> | 237.8 ms | 1.147 s (4.82× slower) | 3.390 s | 4.789 s (1.41× slower) | 15.70 ms | 51.51 ms (3.28× slower) |
| 2<sup>24</sup> | 887.2 ms | 4.660 s (5.25× slower) | 5.194 s | 8.737 s (1.68× slower) | 18.92 ms | 68.36 ms (3.61× slower) |

The values of the two rounds of each machine (three on the EPYC Milan, where the version above ran
five times) came within, at the most: EPYC Milan 10.7% for the reference and 14.3% for kafes-akita,
Xeon Sapphire Rapids 2.1% for the reference and 4.2% for kafes-akita, EPYC Genoa 0.9% for the
reference and 2.6% for kafes-akita, Neoverse V2 1.5% for the reference and 1.8% for kafes-akita,
Neoverse N1 1.3% for the reference and 1.6% for kafes-akita.

**The parameters differ.** The reference's presets target 128 bits against a quantum adversary in
the ADPS16 model with the ℓ<sub>∞</sub> route of its SIS tables, and kafes-akita's 100 bits against
a classical one (`docs/parameters.md`), with other schedules and features. At 2<sup>22</sup>
evaluations the reference's root commits to 4 digits of base 2<sup>8</sup> in a ring of degree
2048 with a matrix of rank 1, 64 blocks of 32 elements, and its proof takes 61,285 bytes in 5
folds and a terminal whose response is Golomb-coded. kafes-akita's root commits to 8 digits of base
16 in a ring of degree 512 with **A** of rank 3, 64 blocks of 128 elements, and its proof takes
78,020 bytes in 5 folds and a terminal of fixed-width coefficients. Both draw their root's fold
challenges with 31 coefficients ±1 and 10 coefficients ±2.

**What stands in the way.** kafes-akita is faster than the reference at 25 of these 60 points. It
proves faster at 2<sup>16</sup> and 2<sup>20</sup> on every machine (1.25 to 3.98 times), at
2<sup>22</sup> on the three x86-64 machines (1.11 to 1.77 times) and at 2<sup>24</sup> on the Genoa
(1.42 times), and it commits and verifies faster at 2<sup>16</sup> and 2<sup>20</sup> on the x86-64
machines (1.09 to 2.14 times) but for the commitment at 2<sup>20</sup> on the Sapphire Rapids (1.08
times slower). It is slower in every commitment and verification at 2<sup>22</sup> and
2<sup>24</sup> (1.34 to 5.71 times), in those at 2<sup>16</sup> and 2<sup>20</sup> on the Neoverse
cores (1.06 to 1.81 times), and in the proofs at 2<sup>24</sup> on the EPYC Milan (1.18 times), the Sapphire Rapids (1.01) and the Neoverse cores (1.38 and 1.68), and at
2<sup>22</sup> on the Neoverse cores (1.15 and 1.41). The gaps at 2<sup>22</sup> and 2<sup>24</sup>
come from the presets' work, which this version keeps (its bytes are those of 0.1.0):

- **The commitment.** At 2<sup>22</sup> kafes-akita's root commits to 64 blocks of 128 · 8 =
  1024 digit elements of degree 512 with a matrix of rank 3, and the reference's to 64 blocks of
  32 · 4 = 128 digit elements of degree 2048 with a matrix of rank 1. Both take the products in
  two primes (kafes-math's of 50 bits, the reference's of 30 bits in 32-bit words), so that per
  prime kafes-akita transforms 65,536 elements of degree 512 against 8,192 of degree 2048, 1.6
  times the butterflies, and multiplies 3 · 65,536 · 512 = 100,663,296 coefficients pointwise
  against 8,192 · 2048 = 16,777,216, six times as many. These products took 51% of the cycles of a
  run that set up and committed four times at 2<sup>22</sup> on the EPYC Milan
  (`commit::products`, `perf`, before the matrices were kept). The reference's transforms of
  32-bit words also take eight lanes of AVX2 where kafes-math's of doubles take four.
- **The verifier.** It evaluates the matrices of the setup at α, in time linear in the setup (App.
  C.4): the root's **A** has 3 · 1024 · 512 = 1,572,864 coefficients at 2<sup>22</sup> and
  3,145,728 at 2<sup>24</sup>, against the reference's 262,144 and 524,288, and these evaluations
  take 34% of a verification at 2<sup>22</sup> on the EPYC Milan (`relation::matrix_at`).
- **The response.** At 2<sup>24</sup> it sums the sparse products of 128 challenges of 41 terms
  over blocks of 256 · 8 · 512 = 1,048,576 coefficients, against the reference's 64 · 4 · 2048 =
  524,288, and takes 0.62 s of a proof on the EPYC Milan (13%).
- **The Neoverse cores.** The reference has NEON kernels of its own for its transforms of 32-bit
  and 16-bit words and for its decompositions (`ntt/neon`, `decompose_fold_neon.rs`). kafes-math's
  transforms and kafes-akita's kernels run the build's code there, NEON as the compiler
  vectorizes it, and the commitments and verifications are 1.06 to 1.81 times slower even at
  2<sup>16</sup> and 2<sup>20</sup>.

kafes-akita's search (`tools/presets.py`, `docs/parameters.md`) covers roots of degree 64 to
2048 and keeps the schedule of the smallest proof under its model at 100 bits, with its own
features (a terminal of fixed-width coefficients, among others), and weighs no time. A search that
weighs the work of the commitment and of the verifier is the way to presets that match the
reference there, for a later version with new bytes. Within these presets, two measured costs
remain: with the feature
`parallel` on one thread a commitment at 2<sup>22</sup> took 774 and 836 ms in two runs on the
EPYC Milan against 579 and 644 ms for a build without it, part of it the allocator's page faults
on the pool's thread (715 ms with glibc's thresholds raised), and the response could sum its
blocks in 16-bit lanes, flushed to 32 bits every 64 blocks, which would halve its vector
operations.


## Where the time goes

Measured on the EPYC Milan at 2<sup>22</sup> evaluations, one run each, with a build of the crate
without `parallel` that adds timers around the phases (a patch for the measurement, not part of
the crate), on core 62 (the timers of the prover take every fold's phases together):

| prover | 0.1.0 | this version |
|---|---|---|
| range check (the product tree and its stages) | 14.31 s | 544 ms |
| fused relation sum-check | 6.185 s | 665 ms |
| batched row of the relation (its table) | 684 ms | 233 ms |
| range weights and the summand's tables | 840 ms | 39 ms |
| partials | 421 ms | 148 ms |
| nonces, fold challenges and response | 407 ms | 166 ms |
| quotients | 388 ms | 358 ms |
| commitments to the successor witnesses | 444 ms | 124 ms |
| terminal and the rest | 45 ms | 13 ms |
| proof | 23.75 s | 2.298 s |

| verifier | 0.1.0 | this version |
|---|---|---|
| batched row: its table (0.1.0), its targets and the matrices at α (this version) | 649.7 ms | 8.86 ms |
| batched row at the point: binding the table (0.1.0), the structured evaluation | 545.8 ms | 5.00 ms |
| range weights at the point | 777.5 ms | 0.10 ms |
| terminal | 5.37 ms | 3.50 ms |
| openings, range check and sum-checks | 1.49 ms | 1.21 ms |
| verification | 1.982 s | 18.99 ms |

`perf record -g`, one thread on core 62, gives the shares of the cycles of whole runs at
2<sup>22</sup>: a run that sets up, commits once and proves once, one that sets up and commits
four times, and one that sets up and verifies a stored proof 200 times. With 0.1.0 the products
of *E* (`Fqk::mul`, one call a product) took 59% of the run that proves and the generic
sum-check engine 16%, and kafes-math's forward transforms took 58% of the run that commits, as
each block of the source transformed the matrix again. With this version the products by the
prepared matrices, kafes-math's code inlined into `commit::products`, take 51% of the run that
commits and 13% of the run that proves (its commitment included), the fused sum-check's rounds in
lanes 8%, the dense rounds of the range check 6% and the bindings 5% of that run, and the
matrices at α (`relation::matrix_at`) take 34% of the run that verifies, the structured
evaluation 23%, SHAKE128 7% and kafes-math's transforms 6%.

## What changed

The largest first:

- **The range check by digit classes.** The stages of the product tree held one table per factor
  in *E* and took a generic product of degree up to 5 per pair. They now hold their tables as
  functions of the witness's digits while few classes of digits meet many pairs, sum the
  equality weights of the pairs of each pair of classes, and evaluate the summand once per pair
  of classes, then go on with dense tables in lanes.
- **The fused sum-check by structure.** Its rounds evaluate *w*(*m* + (*w* + 1)*k*), two products
  a node, its first round sums over pairs of digits exactly in `i128`, and its range weights
  *k* are never written out (`src/fused.rs`).
- **The structured verifier** (`src/structured.rs`, the paper's Section 7.5 and Appendices B and
  C), in place of the tables of the weights.
- **Arithmetic of *E* on words and in lanes.** The hot loops reduce products of *E* with
  2<sup>32</sup> ≡ 99 on 64-bit words, and the dense rounds, the bindings, the equality tables,
  the batched row and the matrices at α take eight elements side by side (`src/lanes.rs`), whose
  32-bit products compile to `vpmuludq` with AVX2 or AVX-512.
- **Prepared matrices.** Commitments, compressions and the opening image multiply four source
  vectors at a time by the matrix in the transform domain (kafes-math's `Ring::prepare_short`),
  which the context keeps after its first use, as the reference's setup prepares its matrices. The
  response sums the sparse products of the fold challenges in `i32` blocks, the quotients
  transform each vector once for all the rows of a matrix, and the partials of the evaluation
  trace multiply by embedded weights of seven coefficients as sparse elements.

Tried and not kept, one run each: binding the fused tables in the pass that evaluates the next
round, which saved no time that the runs could tell from their spread at 2<sup>22</sup>, tables of
*E* as four arrays of coordinates, whose binding took 9.8 against 10.4 ns an entry in a
micro-benchmark (bounded by memory), too little for a second layout, and blocks of 32 or 128
entries for the response in `i32`, which took 153 and 155 ms at 2<sup>22</sup> against 134 ms for
blocks of 64. A build without the feature `parallel` proved in 919.8 ms and 2.742 s at
2<sup>20</sup> and 2<sup>22</sup>, against 909.4 ms and 2.573 s for the default build on one
thread in the run after it, with a standard deviation over its samples of 98 ms at
2<sup>22</sup> against 20 ms: no gain from leaving Rayon out.

No other number of threads was measured. Both versions divide their work among Rayon's threads,
and this file measures one.
