# kafes-akita: Performance

Part of the documentation of kafes-akita, whose
[README](https://github.com/etairi/kafes/blob/main/akita/README.md) gives the overview.

## Method

`benches/akita.rs` (criterion 0.8) times the commitment, the proof and its verification at the
four presets of `Schedule::preset` (100 bits), for polynomials of 2<sup>16</sup>, 2<sup>20</sup>,
2<sup>22</sup> and 2<sup>24</sup> evaluations. It is built with
`cargo bench -p kafes-akita --bench akita --no-run` and run on one thread of each of five
machines, on the EPYC Milan as

```sh
RAYON_NUM_THREADS=1 taskset -c 62 nice -n 19 <the bench binary> --bench
```

and on the others pinned to vCPU 3 (`taskset -c 3`):

| | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs | Intel Xeon Platinum 8481C, a virtual machine with 8 vCPUs | AMD EPYC 9B14, a virtual machine with 8 vCPUs | Arm Neoverse V2 (CPU part 0xd4f), a virtual machine with 8 vCPUs | Ampere Altra, Neoverse N1 (CPU part 0xd0c), a virtual machine with 8 vCPUs |
| instructions | AVX2, FMA (no AVX-512) | AVX-512 with IFMA | AVX-512 with IFMA | NEON, SHA3, SVE2 | NEON |
| system | Linux 7.0 (Ubuntu 24.04) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) |
| compiler | rustc 1.100.0 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 |
| core | 62, pinned, at nice 19, with the machine's other jobs on other cores | vCPU 3, the others idle | vCPU 3, the others idle | vCPU 3, the others idle | vCPU 3, the others idle |

On x86-64 the build is for x86-64-v3 (`.cargo/config.toml`) and on AArch64 for the target's
baseline, with the release profile (fat LTO, one codegen unit) and the default features. The
products in the rings take kafes-math's transforms, and the crate's own kernels run in
`kafes_simd::vectorize`. Both are compiled for several instruction sets and chosen at run time:
AVX2 with FMA on the EPYC Milan, AVX-512 on the Sapphire Rapids and the Genoa, and the build's
code, which has NEON, on the Neoverse cores. With one thread in Rayon's pool, every loop runs on
the calling thread (kafes-math's `par`).

The evaluations and the point are uniform from a fixed seed, and the matrices come from 32 zero
bytes. The setup (`Akita::new`, the expansion of the matrices) is not timed. Each proof of the
bench is verified once before the measurements. A value is criterion's median of its 10 samples
(the median in its `estimates.json`), and where a version ran several times, the mean of its
medians. The EPYC Milan ran other jobs on its other cores throughout, so its values are those of a
loaded machine.

## Against the reference implementation

**How the two ran.** The reference is the paper's implementation at commit c0cb822f
(Apache-2.0 OR MIT), its `examples/profile` in the mode `dense_fp32`, the same field and
extension of degree 4, built as its workspace builds it (rustc 1.95.0 from its toolchain file, its
default features `parallel` and `transcript-blake2b` with `profile-ci-fp32`, the release profile)
with `-C target-cpu=x86-64-v3` on x86-64, as kafes-akita is, and run on one thread:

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
of all rounds. On each machine the two ran in turn, the reference, kafes-akita, the reference,
kafes-akita: three rounds on the EPYC Milan, two on the others.

In each table the factor after a value of kafes-akita is how many times faster than the
reference it is, or how many times slower.

On the EPYC Milan:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 9.276 ms | 4.822 ms (1.92×) | 992.8 ms | 331.4 ms (3.00×) | 8.941 ms | 6.067 ms (1.47×) |
| 2<sup>20</sup> | 69.25 ms | 63.79 ms (1.09×) | 1.876 s | 849.6 ms (2.21×) | 14.02 ms | 11.07 ms (1.27×) |
| 2<sup>22</sup> | 238.1 ms | 394.3 ms (1.66× slower) | 2.634 s | 2.275 s (1.16×) | 15.18 ms | 15.06 ms (1.01×) |
| 2<sup>24</sup> | 925.3 ms | 1.656 s (1.79× slower) | 4.094 s | 4.340 s (1.06× slower) | 18.37 ms | 14.42 ms (1.27×) |

On the Xeon Sapphire Rapids:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 7.134 ms | 4.371 ms (1.63×) | 679.8 ms | 216.0 ms (3.15×) | 6.464 ms | 4.952 ms (1.31×) |
| 2<sup>20</sup> | 53.84 ms | 57.05 ms (1.06× slower) | 1.292 s | 551.3 ms (2.34×) | 10.13 ms | 8.444 ms (1.20×) |
| 2<sup>22</sup> | 186.2 ms | 283.7 ms (1.52× slower) | 1.817 s | 1.388 s (1.31×) | 11.08 ms | 11.78 ms (1.06× slower) |
| 2<sup>24</sup> | 689.9 ms | 1.143 s (1.66× slower) | 2.793 s | 2.597 s (1.08×) | 12.91 ms | 11.22 ms (1.15×) |

On the EPYC Genoa:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 6.245 ms | 2.809 ms (2.22×) | 702.1 ms | 168.5 ms (4.17×) | 6.079 ms | 3.850 ms (1.58×) |
| 2<sup>20</sup> | 46.11 ms | 35.14 ms (1.31×) | 1.340 s | 401.0 ms (3.34×) | 9.776 ms | 7.037 ms (1.39×) |
| 2<sup>22</sup> | 157.5 ms | 213.0 ms (1.35× slower) | 1.892 s | 985.2 ms (1.92×) | 10.67 ms | 9.930 ms (1.07×) |
| 2<sup>24</sup> | 586.5 ms | 752.8 ms (1.28× slower) | 2.921 s | 1.867 s (1.56×) | 12.71 ms | 9.496 ms (1.34×) |

On the Neoverse V2:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 4.665 ms | 5.030 ms (1.08× slower) | 701.3 ms | 350.5 ms (2.00×) | 5.729 ms | 6.207 ms (1.08× slower) |
| 2<sup>20</sup> | 34.75 ms | 63.42 ms (1.82× slower) | 1.327 s | 869.9 ms (1.53×) | 8.819 ms | 10.93 ms (1.24× slower) |
| 2<sup>22</sup> | 118.7 ms | 333.5 ms (2.81× slower) | 1.853 s | 2.021 s (1.09× slower) | 9.580 ms | 14.48 ms (1.51× slower) |
| 2<sup>24</sup> | 441.6 ms | 1.278 s (2.89× slower) | 2.821 s | 3.629 s (1.29× slower) | 11.39 ms | 13.30 ms (1.17× slower) |

On the Neoverse N1:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 8.323 ms | 9.218 ms (1.11× slower) | 1.260 s | 771.1 ms (1.63×) | 9.235 ms | 11.26 ms (1.22× slower) |
| 2<sup>20</sup> | 68.24 ms | 117.7 ms (1.72× slower) | 2.415 s | 1.938 s (1.25×) | 14.39 ms | 21.64 ms (1.50× slower) |
| 2<sup>22</sup> | 237.1 ms | 584.0 ms (2.46× slower) | 3.391 s | 4.573 s (1.35× slower) | 15.76 ms | 29.82 ms (1.89× slower) |
| 2<sup>24</sup> | 883.0 ms | 2.267 s (2.57× slower) | 5.186 s | 8.216 s (1.58× slower) | 18.90 ms | 26.66 ms (1.41× slower) |

The values of the rounds of each machine came within, at the most: EPYC Milan 12.4% for the
reference and 6.6% for kafes-akita, Xeon Sapphire Rapids 1.9% and 6.0%, EPYC Genoa 1.6% and 5.5%,
Neoverse V2 0.9% and 0.6%, Neoverse N1 2.1% and 10.4%. On every machine the tests found the pinned
digests of kafes-akita (`tests/pinned.rs`) with one, three and eight threads, without the feature
`parallel` and with `KAFES_SCALAR` set, and the tests of the workspace passed on one thread, the
pinned digests of kafes-greyhound, kafes-hachi and kafes-jindo included.

**The parameters differ.** The reference's presets target 128 bits against a quantum adversary in
the ADPS16 model with the ℓ<sub>∞</sub> route of its SIS tables, and kafes-akita's 100 bits against
a classical one (`docs/parameters.md`). At 2<sup>22</sup> and 2<sup>24</sup> kafes-akita's roots
are the reference's: four digits of base 2<sup>8</sup> in the ring of degree 2048 with a matrix of
rank 1, 64 and 128 blocks of 32 and 64 elements, packing in the subring of degree 64 with the
challenges (31, 10), and **B** and **D** of rank 1 at degree 256, **B** in 8 slices. After the root
the schedules differ: the reference's sizes are not powers of two and its last folds and terminal
take the Euclidean route with a Golomb-coded response, where kafes-akita's witnesses are powers of
two, its folds are those of the smallest proof under its model and its terminal sends fixed-width
coefficients. Its proofs take 78,020 and 78,916 bytes at 2<sup>22</sup> and 2<sup>24</sup>, the
reference's 61,285 and 61,783. At 2<sup>16</sup> and 2<sup>20</sup> kafes-akita keeps 0.1.0's
presets (roots of degree 512, of rank 2 and 3 on 4 and 3 digits), whose proofs take 71,987 and
75,300 bytes, the reference's 57,005 and 60,476.

**What stands in the way.** kafes-akita is faster than the reference at 31 of these 60 points,
against 25 for the first optimization pass: 9 on the EPYC Milan, 8 on the Sapphire Rapids, 10 on
the Genoa and 2 on each Neoverse core. It proves faster at every size on the x86-64 machines but
at 2<sup>24</sup> on the EPYC Milan (1.06 times slower), and at 2<sup>16</sup> and 2<sup>20</sup>
on the Neoverse cores. It commits faster at 2<sup>16</sup> on the x86-64 machines and at
2<sup>20</sup> on the EPYC Milan and the Genoa, and verifies faster on the x86-64 machines but at
2<sup>22</sup> on the Sapphire Rapids (1.06 times slower), where the EPYC Milan's 1.01 times is
within the spread of its rounds. Where it is slower, the profiles say why (`perf record -g` of
whole runs as in the next section, with `-e cpu-clock` on the instances, whose virtual machines
expose no counters, and the shares are of the cycles of the run):

- **The commitments at 2<sup>22</sup> and 2<sup>24</sup>** (1.28 to 1.79 times slower on the
  x86-64 machines, 2.46 to 2.89 on the Neoverse cores), **at 2<sup>20</sup> on the Sapphire
  Rapids (1.06) and on the Neoverse cores, and at 2<sup>16</sup> on the Neoverse cores (1.08 and
  1.11).** The roots of 2<sup>22</sup> and 2<sup>24</sup> do the reference's work, four digits a
  coefficient in degree 2048, and the transforms take most of it: kafes-math transforms in
  doubles, two primes of 50 bits, four lanes with AVX2, eight with AVX-512 and two with NEON,
  where the reference transforms 32-bit words, eight lanes with AVX2, sixteen with AVX-512 and four
  with its own NEON kernels. The forward transforms and the conversions into their lanes
  (`TransformLanes`) take 35 and 40% of the cycles of three commitments at 2<sup>22</sup> on the
  Genoa and the Sapphire Rapids, and the products, transforms included, 69 and 72% on the Neoverse
  V2 and N1. A commitment also writes the digits of its blocks as 64-bit words to fresh memory,
  128 MiB at 2<sup>22</sup> and 512 MiB at 2<sup>24</sup>, and the kernel's page faults take 38%
  of the cycles of three commitments at 2<sup>22</sup> on the EPYC Milan, 20 and 25% on the
  Sapphire Rapids and the Genoa (`asm_exc_page_fault`, with its callees). At 2<sup>16</sup> and
  2<sup>20</sup> 0.1.0's roots take 4 and 3 digits in degree 512 with **A** of rank 2 and 3.
- **The proofs at 2<sup>24</sup> on the EPYC Milan (1.06 times slower) and at 2<sup>22</sup> and
  2<sup>24</sup> on the Neoverse cores (1.09 to 1.58).** On the EPYC Milan page faults
  (`do_anonymous_page`) take 20% of the cycles of a commitment and a proof at 2<sup>24</sup> and
  memmove 12%: kafes-akita keeps its
  digits and witnesses in 64-bit words and its tables of *E* in four 64-bit words an element, and
  its bench peaked at a resident set of 1.95 GB against 259 MB for the reference's profile at
  2<sup>24</sup>. On the Neoverse cores the commitments inside the proof take 22 and 20% of a
  commitment and a proof at 2<sup>24</sup>, and the rounds of the fused sum-check and of the range
  check 26 and 29%, in the build's code.
- **The verifications on the Neoverse cores (1.08 to 1.89 times slower) and at 2<sup>22</sup> on
  the Sapphire Rapids (1.06).** The matrices at α take 21% of the cycles of 60 verifications at
  2<sup>22</sup> on the Sapphire Rapids and the Genoa (`matrices_at`, its two loops), and at least
  28% on both Neoverse cores, whose 32-bit products into 64-bit sums run the build's code there.
  The structured evaluation of the weights takes 10 and 13% on the x86-64 instances and the
  evaluation of the public rows 9.5 and 10.5%. The reference's setup has 524,288 elements at
  2<sup>22</sup> (its log), where kafes-akita's verifier evaluates 2.26 million coefficients of its
  folds' matrices.
- **The Neoverse cores** run kafes-math's transforms and kafes-akita's kernels in the build's
  code, NEON as the compiler vectorizes it: this version has no NEON kernels through kafes-simd's
  dispatch, while the reference has its own for its transforms and decompositions.

## Where the time goes

`perf record -g` at 999 Hz on core 62, with a profiling driver (not part of the crate) built with
frame pointers, gives the shares of the cycles of whole runs on the EPYC Milan, each of which
also sets up the context and draws the inputs (the expansion of the setup, the uniform
evaluations and the value at the point take the rest of a run):

| run | shares of its cycles |
|---|---|
| three commitments at 2<sup>22</sup> | the products by the prepared matrix 44% (kafes-math's forward transforms 23%), the decomposition of the blocks into digits 17%, memmove 13%, and the kernel's page faults 38% across them |
| a commitment at 2<sup>24</sup> | the products 36% (forward transforms 19%), the digits 15%, memmove 15%, page faults (`do_anonymous_page`) 25% |
| a commitment and a proof at 2<sup>22</sup> | the fused sum-check's rounds 25%, the stages of the range check 15%, the bindings 13%, the commitments 16%, page faults 32% |
| a commitment and a proof at 2<sup>24</sup> | the fused sum-check's rounds 16%, the stages of the range check 11%, the bindings 11%, the response 5.5%, the commitments 22%, memmove 12%, page faults (`do_anonymous_page`) 20% |
| 60 verifications at 2<sup>22</sup>, 61% of the run | the matrices at α 16%, the structured evaluation of the weights 9.5%, the evaluation of the public rows 8.2% |

The page faults are those of fresh memory: a commitment writes the digits of its blocks as 64-bit
words, 4 · 2<sup>22</sup> of them at 2<sup>22</sup> (128 MiB) and 4 · 2<sup>24</sup> at
2<sup>24</sup> (512 MiB), and a proof its tables of *E* as four 64-bit words an element, each time
in memory that the allocator takes from the system anew. A bench run of every preset peaked at a
resident set of 1.95 GB, and the reference's profile at 2<sup>24</sup> (a commitment, a proof and a
verification, repeated) at 259 MB (`/usr/bin/time -v`).

## What changed

Against the first optimization pass (the previous version of this file), on the EPYC Milan:

- **The presets of 2<sup>22</sup> and 2<sup>24</sup>** take the reference's roots
  (`docs/parameters.md`): six times fewer pointwise products and 44 against 72 levels of
  butterflies per coefficient in a commitment, half the response's work, and a matrix **A** six
  times smaller to evaluate at α. The first pass measured, alternating with the reference in its
  own session, commitments of 814.8 ms and 3.272 s, proofs of 2.357 and 4.697 s and verifications
  of 22.11 and 27.21 ms at 2<sup>22</sup> and 2<sup>24</sup>, against 394.3 ms and 1.656 s,
  2.275 and 4.340 s, and 15.06 and 14.42 ms here.
- **One thread runs on the calling thread** (kafes-math's `par::dispatch`): with Rayon's pool of
  one thread, every loop runs as the sequential loop where it is called, without Rayon's jobs and
  the hand-over to the pool's thread, which allocates from its own arena. The first pass measured a
  commitment at 2<sup>22</sup> without the feature `parallel` at 579 and 644 ms against 774 and
  836 ms with it on one thread.
- **A scratch for the products** (kafes-math's `Ring::mat_vec_prepared_pieces_many_with`): one
  per worker for every group of four blocks of a commitment, where each group allocated 16 MiB of
  transforms anew.
- **The matrices of a fold at α from shared chunks** (`relation::matrices_at`): the matrices are
  prefixes of one stream, so the chunks of the least degree are evaluated once over the longest and
  those of each larger degree derived from them, 2.26 million coefficients over the folds at
  2<sup>22</sup> where the matrices one by one took 4.03 million.

Tried and not kept:

- **The reference's roots at 2<sup>16</sup> and 2<sup>20</sup>.** With them (the build before the
  scratch and the shared chunks), the EPYC Milan measured, in one round alternated with the
  reference, commitments of 9.433 and 71.65 ms, proofs of 585.1 ms and 1.432 s and verifications of
  8.981 and 13.72 ms, and the Sapphire Rapids, in two rounds, 7.638 and 78.82 ms, 401.9 and 989.1 ms,
  and 7.218 and 11.34 ms (the first round's medians), all slower than with 0.1.0's presets in the
  tables above. Four digits of degree 2048 take 44 levels of butterflies per coefficient against
  36 and 27 for 0.1.0's roots, and the reference's roots double the successor witness there.
- **The reference's folds after its root**, as far as kafes-akita can run them, for which the model of
  `tools/presets.py` gave larger proofs or larger successor witnesses, except the first fold of
  2<sup>24</sup>, which the preset takes (`docs/parameters.md`).

The first pass, from 0.1.0: the range check by digit classes, the fused sum-check by structure,
the structured verifier (the paper's Section 7.5 and Appendices B and C), arithmetic of *E* on
words and in lanes of eight elements, and prepared matrices kept in the transform domain by the
context. 0.1.0's commitments, proofs and verifications at 2<sup>16</sup> and 2<sup>20</sup>, whose
presets this version keeps, took 13.50 and 187.0 ms, 3.482 and 8.914 s, and 165.3 and 528.2 ms on
the EPYC Milan in that pass.
