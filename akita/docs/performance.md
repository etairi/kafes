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
| compiler | rustc 1.100.0 | rustc 1.101.0 | rustc 1.101.0 | rustc 1.101.0 | rustc 1.101.0 |
| core | 62, pinned, at nice 19, with the machine's other jobs on other cores | vCPU 3, the others idle | vCPU 3, the others idle | vCPU 3, the others idle | vCPU 3, the others idle |

On x86-64 the build is for x86-64-v3 (`.cargo/config.toml`) and on AArch64 for the target's
baseline, with the release profile (fat LTO, one codegen unit) and the default features. The
products in the rings take kafes-math's transforms (the commitments' in one transform prime,
kafes-math's split products), and the crate's own kernels run in `kafes_simd::vectorize`. Both
are compiled for several instruction sets and chosen at run time: AVX2 with FMA on the EPYC
Milan, AVX-512 on the Sapphire Rapids and the Genoa, and the build's code, which has NEON, on the
Neoverse cores, where the matrices at α run on kafes-simd's NEON dot products. With one thread in
Rayon's pool, every loop runs on the calling thread (kafes-math's `par`).

The evaluations and the point are uniform from a fixed seed, and the matrices come from 32 zero
bytes. The setup (`Akita::new`, the expansion of the matrices) is not timed. Each proof of the
bench is verified once before the measurements. A value is criterion's median of its 10 samples
(the median in its `estimates.json`), and where a version ran several times, the mean of its
medians. The EPYC Milan ran other jobs on its other cores throughout, so its values are those of a
loaded machine.

## Against the reference implementation

**How they ran.** The reference is the paper's implementation at commit c0cb822f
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
of all rounds. On each machine the reference, kafes-akita 0.2.0 and this version ran in turn,
round after round: three rounds on the EPYC Milan, two on the others.

In each table the factor after a value of kafes-akita is how many times faster than the
reference it is, or how many times slower.

On the EPYC Milan:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 9.651 ms | 2.534 ms (3.81×) | 1.039 s | 324.0 ms (3.21×) | 9.401 ms | 3.926 ms (2.39×) |
| 2<sup>20</sup> | 71.77 ms | 32.83 ms (2.19×) | 1.941 s | 841.5 ms (2.31×) | 14.69 ms | 9.047 ms (1.62×) |
| 2<sup>22</sup> | 249.2 ms | 168.9 ms (1.48×) | 2.716 s | 2.297 s (1.18×) | 16.07 ms | 13.22 ms (1.22×) |
| 2<sup>24</sup> | 925.5 ms | 671.5 ms (1.38×) | 4.137 s | 4.342 s (1.05× slower) | 19.14 ms | 12.94 ms (1.48×) |


On the Xeon Sapphire Rapids:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 7.143 ms | 2.470 ms (2.89×) | 678.9 ms | 207.9 ms (3.27×) | 6.454 ms | 2.973 ms (2.17×) |
| 2<sup>20</sup> | 54.14 ms | 31.38 ms (1.73×) | 1.293 s | 532.9 ms (2.43×) | 10.10 ms | 6.697 ms (1.51×) |
| 2<sup>22</sup> | 186.2 ms | 137.6 ms (1.35×) | 1.818 s | 1.352 s (1.35×) | 11.05 ms | 9.953 ms (1.11×) |
| 2<sup>24</sup> | 689.5 ms | 522.0 ms (1.32×) | 2.794 s | 2.409 s (1.16×) | 12.97 ms | 9.491 ms (1.37×) |


On the EPYC Genoa:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 6.289 ms | 1.789 ms (3.52×) | 703.0 ms | 166.4 ms (4.22×) | 6.113 ms | 2.425 ms (2.52×) |
| 2<sup>20</sup> | 46.03 ms | 21.63 ms (2.13×) | 1.339 s | 399.3 ms (3.35×) | 9.752 ms | 5.845 ms (1.67×) |
| 2<sup>22</sup> | 158.1 ms | 94.78 ms (1.67×) | 1.889 s | 978.3 ms (1.93×) | 10.67 ms | 8.805 ms (1.21×) |
| 2<sup>24</sup> | 586.7 ms | 379.0 ms (1.55×) | 2.926 s | 1.784 s (1.64×) | 12.82 ms | 8.250 ms (1.55×) |


On the Neoverse V2:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 4.604 ms | 2.823 ms (1.63×) | 698.3 ms | 335.8 ms (2.08×) | 5.534 ms | 3.221 ms (1.72×) |
| 2<sup>20</sup> | 34.47 ms | 34.17 ms (1.01×) | 1.322 s | 839.9 ms (1.57×) | 8.607 ms | 6.318 ms (1.36×) |
| 2<sup>22</sup> | 118.3 ms | 153.7 ms (1.30× slower) | 1.846 s | 2.015 s (1.09× slower) | 9.348 ms | 9.224 ms (1.01×) |
| 2<sup>24</sup> | 434.5 ms | 595.5 ms (1.37× slower) | 2.811 s | 3.454 s (1.23× slower) | 11.11 ms | 8.792 ms (1.26×) |


On the Neoverse N1:

| *N* | commit, reference | commit, kafes-akita | prove, reference | prove, kafes-akita | verify, reference | verify, kafes-akita |
|---|---|---|---|---|---|---|
| 2<sup>16</sup> | 8.340 ms | 5.177 ms (1.61×) | 1.261 s | 745.8 ms (1.69×) | 9.266 ms | 6.015 ms (1.54×) |
| 2<sup>20</sup> | 68.15 ms | 65.09 ms (1.05×) | 2.413 s | 1.890 s (1.28×) | 14.30 ms | 13.22 ms (1.08×) |
| 2<sup>22</sup> | 237.3 ms | 280.8 ms (1.18× slower) | 3.386 s | 4.521 s (1.34× slower) | 15.62 ms | 20.01 ms (1.28× slower) |
| 2<sup>24</sup> | 884.8 ms | 1.081 s (1.22× slower) | 5.186 s | 8.069 s (1.56× slower) | 18.96 ms | 18.64 ms (1.02×) |

The values of the rounds of each machine came within, at the most, for the reference, 0.2.0 and this
version: EPYC Milan 3.9%, 10.2% and 8.4%, Xeon Sapphire Rapids 0.9%, 5.4% and 4.0%, EPYC Genoa 1.1%,
2.5% and 2.1%, Neoverse V2 0.8%, 1.1% and 4.2%, Neoverse N1 1.3%, 3.4% and 1.2%. On every machine
the tests found the pinned digests of kafes-akita (`tests/pinned.rs`), kafes-greyhound, kafes-hachi
and kafes-jindo with one, three and eight threads, without the feature `parallel` and with
`KAFES_SCALAR` set, the ignored presets included, and the library tests of kafes-math and
kafes-akita passed.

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

**What stands in the way.** kafes-akita is faster than the reference at 50 of these 60 points,
against 31 for 0.2.0: 11 on the EPYC Milan, 12 on the Sapphire Rapids and on the Genoa, 8 on the
Neoverse V2 and 7 on the Neoverse N1. It verifies faster everywhere but at 2<sup>22</sup> on the
Neoverse N1 (1.28 times slower), proves faster everywhere but at 2<sup>24</sup> on the EPYC Milan
(1.05 times slower) and at 2<sup>22</sup> and 2<sup>24</sup> on the Neoverse cores, and commits
faster on the x86-64 machines and at 2<sup>16</sup> and 2<sup>20</sup> on the Neoverse cores. Where
it is slower, the profiles say why (`perf record -g` of whole runs, as in the next section, with `-e
cpu-clock` on the virtual machines of 8 vCPUs, which expose no counters, and the shares are of the
cycles of the run, which also sets up the context and draws the inputs):

- **The commitments at 2<sup>22</sup> and 2<sup>24</sup> on the Neoverse cores** (1.30 and 1.37
  times slower on the Neoverse V2, 1.18 and 1.22 on the N1). The roots of 2<sup>22</sup> and
  2<sup>24</sup> do the reference's work, four digits a coefficient in degree 2048, and its products
  take 81% of a commitment at 2<sup>22</sup> on the Neoverse V2 (the split products, 60% of a run of
  three commitments, which take 74% of it), and the hottest instructions of its annotation are those
  of the loop of the forward transforms. With one prime, a digit takes one transform in doubles, two
  lanes a NEON register, where the reference transforms 32-bit words in two primes, four lanes a
  register, with its own NEON kernels. The conversion of the digits into the lanes of the transforms
  shows as scalar byte loads (`ldrsb`) in the annotation.
- **The proofs at 2<sup>22</sup> and 2<sup>24</sup> on the Neoverse cores** (1.09 and 1.23 times
  slower on the V2, 1.34 and 1.56 on the N1). The rounds of the fused sum-check and of the range
  check take 27 and 18% of a run of a commitment and a proof at 2<sup>24</sup> on the Neoverse V2,
  their kernels on *E* in lanes 18 and 13%. On AArch64 the compiler keeps the products of 32-bit
  coordinates into 64-bit words of those kernels scalar (the kernel of the fused rounds has 638
  scalar multiplications and no vector one, by the assembly of the build), where x86-64 vectorizes
  them with AVX2 and AVX-512.
- **The proof at 2<sup>24</sup> on the EPYC Milan** (1.05 times slower). Page faults take 34% of the
  cycles of a commitment and a proof at 2<sup>24</sup> (`asm_exc_page_fault` and its callees), most
  of them the proof's: it touches some 430,000 fresh pages, 1.8 GB (where the time goes, below), for
  its tables of *E* of four 64-bit words an element, which every fold allocates anew, where the
  reference's profile peaks at a resident set of 260 MB. On the Sapphire Rapids and the Genoa the
  proofs at 2<sup>24</sup> are faster than the reference's.
- **The verification at 2<sup>22</sup> on the Neoverse N1** (1.28 times slower). The evaluation of
  the public rows and the structured evaluation of the weights, arithmetic of *E* that the compiler
  keeps scalar on AArch64, take 29 and 12% of a run of 60 verifications there, and the matrices at
  α, on the NEON dot products, 18%.

## Against 0.2.0

The same rounds, 0.2.0 against this version, the factor how many times faster this version is:

| machine | *N* | commit, 0.2.0 | commit | prove, 0.2.0 | prove | verify, 0.2.0 | verify |
|---|---|---|---|---|---|---|---|
| EPYC Milan | 2<sup>16</sup> | 5.039 ms | 2.534 ms (1.99×) | 337.1 ms | 324.0 ms (1.04×) | 6.191 ms | 3.926 ms (1.58×) |
| EPYC Milan | 2<sup>20</sup> | 66.38 ms | 32.83 ms (2.02×) | 876.9 ms | 841.5 ms (1.04×) | 11.31 ms | 9.047 ms (1.25×) |
| EPYC Milan | 2<sup>22</sup> | 413.7 ms | 168.9 ms (2.45×) | 2.367 s | 2.297 s (1.03×) | 15.71 ms | 13.22 ms (1.19×) |
| EPYC Milan | 2<sup>24</sup> | 1.766 s | 671.5 ms (2.63×) | 4.479 s | 4.342 s (1.03×) | 14.93 ms | 12.94 ms (1.15×) |
| Xeon Sapphire Rapids | 2<sup>16</sup> | 4.440 ms | 2.470 ms (1.80×) | 214.8 ms | 207.9 ms (1.03×) | 4.954 ms | 2.973 ms (1.67×) |
| Xeon Sapphire Rapids | 2<sup>20</sup> | 55.66 ms | 31.38 ms (1.77×) | 543.2 ms | 532.9 ms (1.02×) | 8.505 ms | 6.697 ms (1.27×) |
| Xeon Sapphire Rapids | 2<sup>22</sup> | 300.3 ms | 137.6 ms (2.18×) | 1.372 s | 1.352 s (1.01×) | 11.84 ms | 9.953 ms (1.19×) |
| Xeon Sapphire Rapids | 2<sup>24</sup> | 1.146 s | 522.0 ms (2.20×) | 2.560 s | 2.409 s (1.06×) | 11.30 ms | 9.491 ms (1.19×) |
| EPYC Genoa | 2<sup>16</sup> | 2.871 ms | 1.789 ms (1.61×) | 173.0 ms | 166.4 ms (1.04×) | 3.896 ms | 2.425 ms (1.61×) |
| EPYC Genoa | 2<sup>20</sup> | 36.15 ms | 21.63 ms (1.67×) | 404.0 ms | 399.3 ms (1.01×) | 7.086 ms | 5.845 ms (1.21×) |
| EPYC Genoa | 2<sup>22</sup> | 216.8 ms | 94.78 ms (2.29×) | 985.3 ms | 978.3 ms (1.01×) | 10.04 ms | 8.805 ms (1.14×) |
| EPYC Genoa | 2<sup>24</sup> | 765.4 ms | 379.0 ms (2.02×) | 1.835 s | 1.784 s (1.03×) | 9.567 ms | 8.250 ms (1.16×) |
| Neoverse V2 | 2<sup>16</sup> | 4.742 ms | 2.823 ms (1.68×) | 338.7 ms | 335.8 ms (1.01×) | 6.124 ms | 3.221 ms (1.90×) |
| Neoverse V2 | 2<sup>20</sup> | 58.53 ms | 34.17 ms (1.71×) | 843.2 ms | 839.9 ms (1.00×) | 10.68 ms | 6.318 ms (1.69×) |
| Neoverse V2 | 2<sup>22</sup> | 311.7 ms | 153.7 ms (2.03×) | 1.971 s | 2.015 s (1.02× slower) | 14.18 ms | 9.224 ms (1.54×) |
| Neoverse V2 | 2<sup>24</sup> | 1.193 s | 595.5 ms (2.00×) | 3.571 s | 3.454 s (1.03×) | 13.07 ms | 8.792 ms (1.49×) |
| Neoverse N1 | 2<sup>16</sup> | 9.495 ms | 5.177 ms (1.83×) | 763.8 ms | 745.8 ms (1.02×) | 11.19 ms | 6.015 ms (1.86×) |
| Neoverse N1 | 2<sup>20</sup> | 117.3 ms | 65.09 ms (1.80×) | 1.929 s | 1.890 s (1.02×) | 21.56 ms | 13.22 ms (1.63×) |
| Neoverse N1 | 2<sup>22</sup> | 611.5 ms | 280.8 ms (2.18×) | 4.552 s | 4.521 s (1.01×) | 29.73 ms | 20.01 ms (1.49×) |
| Neoverse N1 | 2<sup>24</sup> | 2.397 s | 1.081 s (2.22×) | 8.257 s | 8.069 s (1.02×) | 26.57 ms | 18.64 ms (1.43×) |

## Where the time goes

`perf record -g` at 999 Hz on core 62, with a profiling driver (not part of the crate) built with
frame pointers, gives the shares of the cycles of whole runs on the EPYC Milan, each of which also
sets up the context and draws the inputs (the expansion of the setup, the uniform evaluations and
the value at the point take the rest of a run):

| run | shares of its cycles |
|---|---|
| three commitments at 2<sup>22</sup>, 53% of the run | the split products 30% (the forward transforms 17%), the decomposition of the blocks into digits 4.8%, memmove 9.3%, and the kernel's page faults 36% of the run |
| a commitment at 2<sup>24</sup>, 31% of the run | the split products 24% (the forward transforms 12%), memmove 13%, page faults 41% of the run |
| a commitment and a proof at 2<sup>24</sup>, the proof 59% of the run | the fused sum-check's rounds 19%, the quotients 5.5%, the response 5.0%, memmove 8.2%, page faults 34% of the run |
| 60 verifications at 2<sup>22</sup>, 58% of the run | the matrices at α 15%, the evaluation of the public rows 9.9%, the structured evaluation of the weights 9.4%, the terminal's **A** **z** 3.5% |

The page faults are those of fresh memory. Sampled by the kernel's page-fault event
(`perf record -e page-faults`), a run of the driver that commits once and proves once at
2<sup>24</sup> takes about 970,000 faults, 45% of them in the proof: some 430,000 pages, 1.8 GB,
touched fresh by one proof, which allocates its tables of *E*, four 64-bit words an element, anew
at every fold. A bench run of every preset peaked at a resident set of 1.59 to 1.64 GB, against
1.94 to 1.95 GB for 0.2.0 in the same rounds and 260 MB for the reference's profile at
2<sup>24</sup> (`/usr/bin/time -v`).

## What changed

Against 0.2.0. The values of this list come from runs alternated in their own sessions on the
loaded EPYC Milan (criterion medians, the mean of the rounds) and on the quiet virtual machines of
8 vCPUs, logged with their commands, and the tables above from the final rounds:

- **Products in one transform prime** (kafes-math's `Plan::prepare_split` and
  `Plan::mat_vec_split_with`). The commitments multiply vectors of small coefficients: digits of
  at most 2<sup>7</sup> in absolute value at the roots. Each entry of the matrix, centered, is cut
  into *a*<sub>1</sub> 2<sup>16</sup> + *a*<sub>0</sub> with both parts at most 2<sup>15</sup> in
  absolute value, so a sum of 256 products of degree 2048 by a part is at most
  2<sup>8</sup> · 2<sup>11</sup> · 2<sup>15</sup> · 2<sup>7</sup> = 2<sup>41</sup>, below half
  the prime of 50 bits, and its residue is the sum itself. Each entry of a source block is then
  transformed once, in one prime, where 0.2.0 transformed it for two primes and joined them by a
  CRT, and each row is 2<sup>16</sup> *S*<sub>1</sub> + *S*<sub>0</sub> modulo *q*. The products
  of a batch are summed lane by lane right after its transform, without the transforms of a
  piece held in memory. With the source blocks in narrow words (next), two rounds alternated with
  0.2.0 on the EPYC Milan took 2.725, 35.19, 179.4 and 790.5 ms for a commitment at
  2<sup>16</sup> to 2<sup>24</sup>, against 4.503, 60.45, 390.2 and 1640 ms.
- **Source blocks in narrow words.** A commitment keeps its source blocks in the narrowest of
  `i8`, `i16` and `i32` that holds them, the four digits of base 2<sup>8</sup> of the roots of
  2<sup>22</sup> and 2<sup>24</sup> in `i8`: 32 and 64 MiB where `i64` took 128 and 512 MiB, read
  in place by the products and by the response.
- **The vector held once.** Under coefficient packing the packed ring elements are the runs of
  the committed vector, read in place, where 0.2.0 copied them (128 MiB at 2<sup>24</sup>).
- **The terminal's A z on the context's matrix.** The verifier multiplies the response of the
  terminal by **A** (Eq. (128)) as the commitments do, with **A** prepared once in the context, in
  one prime, where 0.2.0 transformed **A**, of rank 14, and the response in two primes at every
  verification. With the three changes above and the next, two rounds alternated with 0.2.0 on the
  EPYC Milan took verifications of 3.671, 8.676, 13.33 and 12.40 ms at 2<sup>16</sup> to
  2<sup>24</sup>, against 6.230, 11.05, 15.52 and 14.57 ms, and commitments of 2.702, 34.58,
  174.3 and 707.1 ms.
- **The witness moved into the fused sum-check**, without a copy (64 MiB at the first fold of
  2<sup>24</sup>).
- **Batches of four lanes.** The split products transform four entries side by side, 64 KiB at
  degree 2048, where kafes-math's other products take eight (128 KiB). Eight lanes against four,
  alternated, gave commitments of 2.744, 35.28, 176.3 and 712.8 ms against 2.577, 31.71, 169.3 and
  657.3 ms in three rounds on the EPYC Milan, 2.997, 36.43, 165.4 and 654.6 ms against 2.810,
  34.21, 155.8 and 613.1 ms in two rounds on the Neoverse V2, and 5.553, 69.34, 294.7 and 1127 ms
  against 5.146, 65.92, 280.5 and 1082 ms on the Neoverse N1, where two lanes gave 5.299, 64.40,
  284.5 and 1101 ms.
- **The low part of a product as its negation.** kafes-math's exact products in doubles subtract
  the low part *h* − *aw* of a product, one fused multiply-subtract on AArch64, whose vectors have
  no fused *ab* − *c*: the loop of a radix-4 pass of the transform takes 176 floating-point
  instructions where it took 192 with the negations (the assembly of the loop for AArch64). The
  doubles are the same. On the EPYC Milan, where both forms are one instruction, two rounds
  alternated gave commitments within the spread of the rounds.
- **NEON dot products for the matrices at α.** On AArch64 the verifier's evaluations at α of the
  setup's matrices, four products of 32-bit words a coefficient into 64-bit sums, which the
  compiler keeps scalar there, run on kafes-simd's `dot_u32x8`: the powers of α cut into 16-bit
  halves, so that the sums of 2<sup>11</sup> products stay below 2<sup>59</sup>, and widening
  multiply-accumulates by element (UMLAL), two coefficients at a time. A test of chunks of 2048 of
  2<sup>21</sup> residues (`timings_of_the_dot_products`) took 0.757 ns a residue against 2.036 for
  the scalar products on the Neoverse V2, and 1.457 against 4.077 on the Neoverse N1.

Tried and not kept:

- **Batches of eight and of two lanes** for the split products, slower than four on every machine
  measured (above).
- **Products in one prime for every caller of kafes-math.** `Plan::prepare_split` is a new
  function, which the commitments of kafes-akita call: the other crates keep their products, in
  two or three primes, so that their speed does not change with this version.

Not done, and where the remaining time goes (above):

- The arithmetic of *E* in lanes on AArch64 (the sum-checks' rounds, the bindings), which the
  compiler keeps scalar there, would take NEON kernels of kafes-simd, as the dot products of the
  matrices at α do.
- The proof's tables of *E* in four 64-bit words an element, allocated at every fold, would take
  32-bit words, or buffers kept from fold to fold, to touch less fresh memory.
- Transforms on 32-bit words (an integer NTT with Montgomery's or Shoup's products) would need two
  primes of 30 bits for the sums of the roots, about 2<sup>41</sup>, where the split products take
  one prime of 50 bits in doubles: not measured here.

The second optimization pass (0.2.0), from 0.1.1: the reference's roots at 2<sup>22</sup> and
2<sup>24</sup>, one thread on the calling thread (kafes-math's `par::dispatch`), a scratch per
worker for the products of a commitment, and the matrices of a fold at α from shared chunks. The
first pass, from 0.1.0: the range check by digit classes, the fused sum-check by structure, the
structured verifier (the paper's Section 7.5 and Appendices B and C), arithmetic of *E* on words
and in lanes of eight elements, and prepared matrices kept in the transform domain by the context.
0.1.0's commitments, proofs and verifications at 2<sup>16</sup> and 2<sup>20</sup>, whose presets
this version keeps, took 13.50 and 187.0 ms, 3.482 and 8.914 s, and 165.3 and 528.2 ms on the
EPYC Milan in that pass.
