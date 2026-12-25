# kafes-jindo: Performance

Part of the documentation of kafes-jindo, whose
[README](https://github.com/etairi/kafes/blob/main/jindo/README.md) gives the overview.

## Method

`benches/jindo.rs` (criterion 0.8) times commitments, proofs and their verification at the
parameter sets of `JindoParams::preset` for polynomials of 2<sup>16</sup>, 2<sup>18</sup> and
2<sup>20</sup> coefficients, at 100 bits with the field `P128K4` (*b* = 2<sup>32</sup> − 80, *k* =
4, 128 bits) and at 128 bits with the field `P255K8` (*b* = 3611623616, *k* = 8, 255 bits), and
at the parameters of the reference implementation (the group `ref`, [below](#against-the-reference-implementation)):

```sh
RAYON_NUM_THREADS=1 taskset -c 61 nice -n 19 cargo bench -p kafes-jindo --bench jindo
RAYON_NUM_THREADS=1 taskset -c 61 nice -n 19 cargo bench -p kafes-jindo --bench jindo -- '/(100|128)/p[0-9a-z]+/20$'
RAYON_NUM_THREADS=1 taskset -c 61 nice -n 19 cargo bench -p kafes-jindo --bench jindo -- '/ref/p255k8/20$'
```

on one thread of each machine, the second line for the presets of 2<sup>20</sup> coefficients
alone and the third for the reference's parameters of 2<sup>20</sup>:

| | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs | Intel Xeon Platinum 8481C, a virtual machine with 8 vCPUs | AMD EPYC 9B14, a virtual machine with 8 vCPUs | Arm Neoverse V2 (CPU part 0xd4f), a virtual machine with 8 vCPUs | Arm Neoverse N1 (Ampere Altra, CPU part 0xd0c), a virtual machine with 8 vCPUs |
| instructions | AVX2, FMA (no AVX-512) | AVX-512 with IFMA | AVX-512 with IFMA | NEON, SHA3, SVE2 | NEON |
| system | Linux 7.0 (Ubuntu 24.04) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) |
| compiler | rustc 1.100.0 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 |
| core | 61, pinned, at nice 19, the rest of the machine loaded by other jobs (a load average of 170 to 240) | 1 of 8, pinned, the others idle | 1 of 8, pinned, the others idle | 1 of 8, pinned, the others idle | 1 of 8, pinned, the others idle |

On the EPYC Milan a run's wall-clock time varied by up to twice another's while its processor
time did not, as the other jobs took the core at times: its values are medians of rounds that
alternate the builds, and its comparisons are the rough ones. 0.1.1's runs on it, in the tables of 0.1.1 below, were on
core 62 with fewer jobs on the machine (a load average of about 220, on other cores).

The build is for x86-64-v3 on x86-64 (`.cargo/config.toml`) and for the baseline on AArch64, with
the release profile (fat LTO, one codegen unit). The transforms of the rings (`src/ntt.rs`) and
their sums of products (`src/rns.rs`) run in `kafes_simd::vectorize`, compiled for the
processor's widest vector instructions, chosen at run time: the bench prints them (`avx2+fma` on
the EPYC Milan, `avx512` on the Sapphire Rapids and the Genoa, `neon`, the build's, on the
AArch64 processors). The transforms of primes below 2<sup>51</sup> run on doubles, each product
exact by fused multiply-adds, on the EPYC Milan and the AArch64 processors, and with AVX-512 IFMA
on 52-bit words on the Sapphire Rapids and the Genoa, and those of larger primes on words. The
sums of products for primes below 2<sup>52</sup> take AVX-512 IFMA on the Sapphire Rapids and the
Genoa, and on AArch64 those for primes below 2<sup>54</sup> take kafes-simd's NEON kernel of
products of halves. The masks' SHAKE128 streams are squeezed 24 at a time by kafes-simd's Keccak
kernels (four states at once with AVX2, eight with AVX-512, three on the Neoverse V2, two with
NEON and one in general-purpose registers, and one at a time on the Neoverse N1, kafes-simd's
choices), and so are the commitment's, eight at a time. The rest of the crate's arithmetic (the
field, the encoding, the rounding and the exact norms), the Gaussian sampler and the other
SHAKE128 streams run in portable code built for the target.

The polynomials and points are uniform from a fixed seed, and the matrices come from 32 zero
bytes. The number of attempts of Π<sub>Agg</sub> is random, geometric with mean *M* ≈ 2.40, so a
proof's time varies, and the bench measures it in three ways:

- `prove`: proofs from a random source that runs on from one iteration to the next, so their
  attempts vary as in use. Its value here is criterion's mean, whose spread is wide.
- `prove-1` and `prove-2`: proofs from a source started from one seed at every iteration, the
  first seed whose proof takes one attempt and the first whose proof takes two, so that each
  repeats the same work. The difference is the time of one attempt, and `prove-1` plus *M* − 1 =
  1.40 such times the expected time of a proof.

A value is criterion's median of its 10 samples (its estimate in `estimates.json`), and for
`prove` the mean. The proofs and commitments of the bench are those that a caller gets, and each
proof of the bench is verified once before the measurements.

## Results

The sizes, printed by the bench (`JindoParams::commitment_bytes` and `proof_bytes(1)`):

| level | field | *N* | *d*, *m*<sub>0</sub>, *m*<sub>1</sub>, *n*<sub>0</sub> | μ, κ, ν | commitment | proof |
|---|---|---|---|---|---|---|
| 100 | `P128K4` | 2<sup>16</sup> | 512, 8, 32, 2 | 7, 6, 4 | 76,801 B | 277,141 B |
| 100 | `P128K4` | 2<sup>18</sup> | 512, 16, 32, 4 | 8, 6, 4 | 153,601 B | 384,533 B |
| 100 | `P128K4` | 2<sup>20</sup> | 512, 16, 64, 8 | 8, 6, 4 | 159,745 B | 685,077 B |
| 128 | `P255K8` | 2<sup>16</sup> | 512, 8, 32, 4 | 9, 7, 5 | 100,353 B | 399,781 B |
| 128 | `P255K8` | 2<sup>18</sup> | 512, 16, 64, 4 | 9, 8, 5 | 212,993 B | 566,885 B |
| 128 | `P255K8` | 2<sup>20</sup> | 512, 16, 128, 8 | 9, 8, 6 | 212,993 B | 1,063,461 B |

The times of this version on one thread of the EPYC Milan, one run of every benchmark (those of
2<sup>20</sup> coefficients from a run of the presets alone, the first pass's right after it):

| level | field | *N* | commit | prove, mean | prove, one attempt | prove, two attempts | an attempt | prove, expected | verify |
|---|---|---|---|---|---|---|---|---|---|
| 100 | `P128K4` | 2<sup>16</sup> | 17.59 ms | 27.62 ms | 13.03 ms | 23.19 ms | 10.16 ms | 27.25 ms | 3.880 ms |
| 100 | `P128K4` | 2<sup>18</sup> | 118.8 ms | 69.30 ms | 31.72 ms | 57.29 ms | 25.57 ms | 67.52 ms | 7.210 ms |
| 100 | `P128K4` | 2<sup>20</sup> | 403.8 ms | 183.1 ms | 91.12 ms | 154.3 ms | 63.22 ms | 179.6 ms | 10.11 ms |
| 128 | `P255K8` | 2<sup>16</sup> | 43.85 ms | 50.68 ms | 26.83 ms | 47.65 ms | 20.82 ms | 55.98 ms | 6.070 ms |
| 128 | `P255K8` | 2<sup>18</sup> | 213.4 ms | 116.9 ms | 55.90 ms | 99.63 ms | 43.73 ms | 117.1 ms | 10.29 ms |
| 128 | `P255K8` | 2<sup>20</sup> | 701.7 ms | 441.7 ms | 189.4 ms | 337.6 ms | 148.2 ms | 396.9 ms | 15.45 ms |

"prove, expected" is one attempt plus 1.40 times "an attempt", and "prove, mean" is criterion's
mean of `prove`, whose attempts vary from sample to sample.

**This version against 0.1.1.** At the presets of 2<sup>20</sup> coefficients, a cell is 0.1.1's
median, this version's and their ratio. On the EPYC Milan 0.1.1's presets ran just after this
version's run of the table above, and on the other machines in the session of the comparison with
the reference implementation, after this version's:

| machine | level | field | commit | prove, one attempt | an attempt | prove, expected | verify |
|---|---|---|---|---|---|---|---|
| EPYC Milan | 100 | `P128K4` | 425.4 ms → 403.8 ms (1.05×) | 253.1 ms → 91.12 ms (2.78×) | 82.09 ms → 63.22 ms (1.30×) | 368.0 ms → 179.6 ms (2.05×) | 15.18 ms → 10.11 ms (1.50×) |
| EPYC Milan | 128 | `P255K8` | 703.2 ms → 701.7 ms (1.00×) | 480.4 ms → 189.4 ms (2.54×) | 159.6 ms → 148.2 ms (1.08×) | 703.8 ms → 396.9 ms (1.77×) | 23.77 ms → 15.45 ms (1.54×) |
| Xeon Sapphire Rapids | 100 | `P128K4` | 238.8 ms → 228.3 ms (1.05×) | 184.7 ms → 59.02 ms (3.13×) | 53.76 ms → 35.87 ms (1.50×) | 260.0 ms → 109.2 ms (2.38×) | 12.17 ms → 7.780 ms (1.56×) |
| Xeon Sapphire Rapids | 128 | `P255K8` | 476.1 ms → 472.0 ms (1.01×) | 365.8 ms → 126.3 ms (2.90×) | 121.6 ms → 92.43 ms (1.32×) | 536.1 ms → 255.7 ms (2.10×) | 19.15 ms → 13.05 ms (1.47×) |
| EPYC Genoa | 100 | `P128K4` | 168.0 ms → 170.2 ms (0.99×) | 150.7 ms → 47.94 ms (3.14×) | 45.49 ms → 31.78 ms (1.43×) | 214.4 ms → 92.43 ms (2.32×) | 10.02 ms → 6.110 ms (1.64×) |
| EPYC Genoa | 128 | `P255K8` | 343.0 ms → 346.2 ms (0.99×) | 310.1 ms → 104.5 ms (2.97×) | 102.9 ms → 76.79 ms (1.34×) | 454.2 ms → 212.0 ms (2.14×) | 15.67 ms → 9.610 ms (1.63×) |
| Neoverse V2 | 100 | `P128K4` | 292.7 ms → 195.4 ms (1.50×) | 200.9 ms → 61.20 ms (3.28×) | 71.15 ms → 45.78 ms (1.55×) | 300.5 ms → 125.3 ms (2.40×) | 12.49 ms → 7.600 ms (1.64×) |
| Neoverse V2 | 128 | `P255K8` | 553.5 ms → 436.7 ms (1.27×) | 402.3 ms → 140.2 ms (2.87×) | 157.7 ms → 105.2 ms (1.50×) | 623.0 ms → 287.4 ms (2.17×) | 19.09 ms → 12.26 ms (1.56×) |
| Neoverse N1 | 100 | `P128K4` | 604.9 ms → 374.4 ms (1.62×) | 422.5 ms → 133.8 ms (3.16×) | 133.9 ms → 101.3 ms (1.32×) | 609.9 ms → 275.7 ms (2.21×) | 25.64 ms → 13.07 ms (1.96×) |
| Neoverse N1 | 128 | `P255K8` | 1.182 s → 938.4 ms (1.26×) | 869.8 ms → 335.0 ms (2.60×) | 292.0 ms → 236.9 ms (1.23×) | 1.279 s → 666.7 ms (1.92×) | 42.11 ms → 24.40 ms (1.73×) |

On the EPYC Milan, where the two runs were not alternated, an alternation of the profiling
program's commitments at 2<sup>20</sup> coefficients (three rounds of three) gave 487.7 ms for
0.1.1 and 441.9 ms for this version with `P128K4`, with 31% fewer processor cycles in user code
(3.06 against 4.45 billion), and 751.3 ms and 763.8 ms with `P255K8`, with 17% fewer (7.05 against
8.46 billion). The rest is the kernel's, which zeroes and maps fresh pages, among them those of the
kept transforms, 4 KiB at a time on that machine: 28% of this version's processor time with
`P255K8`.

**0.1.1 against 0.1.0.** The two builds alternated in one session on each machine, each run of
each build all of the benchmarks of 2<sup>20</sup> coefficients, and a cell is 0.1.0's median,
0.1.1's and their ratio:

| machine | level | field | commit | prove, one attempt | an attempt | prove, expected | verify |
|---|---|---|---|---|---|---|---|
| EPYC Milan | 100 | `P128K4` | 897.0 ms → 432.9 ms (2.07×) | 421.6 ms → 238.5 ms (1.77×) | 202.0 ms → 95.10 ms (2.12×) | 704.5 ms → 371.7 ms (1.90×) | 49.44 ms → 16.07 ms (3.08×) |
| EPYC Milan | 128 | `P255K8` | 1.498 s → 736.2 ms (2.03×) | 940.4 ms → 503.6 ms (1.87×) | 439.4 ms → 173.7 ms (2.53×) | 1.556 s → 746.9 ms (2.08×) | 78.67 ms → 24.77 ms (3.18×) |
| Xeon Sapphire Rapids | 100 | `P128K4` | 763.8 ms → 236.5 ms (3.23×) | 340.5 ms → 188.2 ms (1.81×) | 171.7 ms → 54.15 ms (3.17×) | 580.9 ms → 264.0 ms (2.20×) | 43.95 ms → 11.98 ms (3.67×) |
| Xeon Sapphire Rapids | 128 | `P255K8` | 1.342 s → 469.3 ms (2.86×) | 678.2 ms → 362.5 ms (1.87×) | 380.0 ms → 120.3 ms (3.16×) | 1.210 s → 531.0 ms (2.28×) | 69.54 ms → 18.89 ms (3.68×) |
| EPYC Genoa | 100 | `P128K4` | 546.4 ms → 167.0 ms (3.27×) | 289.9 ms → 151.3 ms (1.92×) | 142.8 ms → 43.98 ms (3.25×) | 489.8 ms → 212.9 ms (2.30×) | 33.24 ms → 9.710 ms (3.42×) |
| EPYC Genoa | 128 | `P255K8` | 979.1 ms → 337.5 ms (2.90×) | 639.3 ms → 312.6 ms (2.05×) | 320.6 ms → 99.05 ms (3.24×) | 1.088 s → 451.2 ms (2.41×) | 51.24 ms → 15.27 ms (3.36×) |
| Neoverse V2 | 100 | `P128K4` | 1.043 s → 304.5 ms (3.43×) | 305.5 ms → 204.7 ms (1.49×) | 199.3 ms → 72.61 ms (2.75×) | 584.6 ms → 306.3 ms (1.91×) | 39.35 ms → 13.01 ms (3.02×) |
| Neoverse V2 | 128 | `P255K8` | 1.989 s → 590.3 ms (3.37×) | 698.3 ms → 408.6 ms (1.71×) | 456.1 ms → 160.1 ms (2.85×) | 1.337 s → 632.7 ms (2.11×) | 63.74 ms → 19.81 ms (3.22×) |
| Neoverse N1 | 100 | `P128K4` | 1.846 s → 609.9 ms (3.03×) | 557.8 ms → 422.1 ms (1.32×) | 343.0 ms → 133.4 ms (2.57×) | 1.038 s → 608.8 ms (1.71×) | 63.50 ms → 25.68 ms (2.47×) |
| Neoverse N1 | 128 | `P255K8` | 3.538 s → 1.194 s (2.96×) | 1.252 s → 868.9 ms (1.44×) | 740.4 ms → 290.9 ms (2.55×) | 2.289 s → 1.276 s (1.79×) | 105.9 ms → 41.88 ms (2.53×) |

On the EPYC Milan the runs are 0.1.1's of every size and one of 0.1.0 just before them, and on
the other machines the second of two pairs of runs. On the Sapphire Rapids and
the Genoa the last run is of this version, with the IFMA kernel of the sums of products, and the
two runs before it of a build without it (and with two loops of the transforms written otherwise),
whose commitments with `P128K4` took 267 and 272 ms on the Sapphire Rapids and 179 and 182 ms on
the Genoa: IFMA saves 7 to 12% of a commitment there, where its primes below 2<sup>52</sup> carry
most of the products, and the other values moved by −4.5% to +1.3%.

**Where the time goes.** On the EPYC Milan at 2<sup>20</sup> coefficients with `P128K4` (perf,
one thread, the shares of the samples of each function, with the profiling program's own set-up
among them):

- 0.1.0, commit: kafes-math's `NttPlan` transforms 29%, the products of the matrices' rows 19%,
  the encoding 10%, the lifts into big integers 7%, the rounding 4%, the conversions into the
  rings 3% and the blinders, drawn as big integers, 3%.
- 0.1.0, prove: the Gaussian masks 18% (SHAKE128 13%), the aggregates of Π<sub>Agg</sub> by
  sparse products 19% (11% for **F**<sup>\*</sup> and **R**, 8% for **t̂** in `i128`), the
  encoding of the sub-polynomials about 12%, the mask's commitment about 10%, the decoding of the
  mask's evaluation 7% and the checks of the opening 4%.
- 0.1.0, verify: the products by sparse challenges in the rings 41%, the products by **A**,
  **B**′ and **D** 17%, the transcript 5% and line 9 over the integers 5%.
- 0.1.1, commit: the sums of products of the matrices' rows 19%, the transforms 17%, the
  encoding 11%, memory copies and page faults 14% (much of it the opening's copy of the
  coefficients, 128 bytes each), SHAKE128 5% (the blinders, the randomness and the program's
  own polynomial), and the rounding 2%.
- 0.1.1, prove: the Gaussian masks 22% (the Keccak kernel 9%), the transforms 15%, the
  encoding 12%, the products of the mask's commitment 11% and the aggregates 9%, the row sums
  of Π<sub>Split</sub> 6% and the checks of the opening 4%.
- 0.1.1, verify: the products by **A**, **B**′ and **D** 19%, the transcript 14%, the
  conversions of the proof's integers into the rings 11%, the products by sparse challenges 6%
  in the rings and 5% in ℤ<sub>*p*</sub>\[*X*\]/(*X*<sup>γ</sup> − *b*) (line 10), and line 9
  6%.

These are inclusive shares, which overlap (a function's share holds those of what it calls).
This version's, at the reference's parameters of 2<sup>20</sup> coefficients on the EPYC Milan,
are self shares, each function's own samples within the timed loop: for a commitment the sums of
products of the inner commitments 18%, the transforms 15%, the encoding 10% and the canonical
values of the coefficients 4%, the copy and check of the coefficients 4%, kernel code about 5%,
copies and fills of memory 4%, the lifts and roundings 3% and the Keccak kernel 2%. For a proof of one attempt: the Keccak kernel of the
masks 16%, the row sums of Π<sub>Split</sub> 13%, the sums of products 13%, the loops of
Π<sub>Agg</sub>'s masks and aggregates about 13%, and the responses of Π<sub>Quad</sub> and
**z** 3% each.

**What 0.1.1's times showed.** On the EPYC Milan, against the run of 0.1.0 of every size just
before 0.1.1's, a commitment took 2.0 to 3.1 times less time (the most at 2<sup>16</sup> coefficients), an
attempt of Π<sub>Agg</sub> 2.1 to 3.2 times less, an expected proof 1.9 to 2.3 times less and a
verification 3.1 to 3.6 times less. At 2<sup>20</sup> coefficients with AVX-512 (the Sapphire Rapids
and the Genoa) and on the Neoverse cores the vector kernels gain more: commitments 2.9 to 3.4 times
faster, attempts 2.5 to 3.3 times. A proof of one attempt gains least, 1.3 to 2.1 times on every
machine, as Π<sub>Split</sub>, the encoding of the sub-polynomials and the field's arithmetic, which
no kernel covers, take much of it, and so do the Gaussian sampler and SHAKE128, whose words are the
same as 0.1.0's. A commitment takes 3.3 to 6.1 times longer per factor of four in *N*, as the shapes
change with *N*, and a verification 1.4 to 1.7 times longer. At 128 bits with the field of 255 bits
each operation costs 1.4 to 2.5 times as much as at 100 bits with the field of 128 bits: μ, κ, ν and
the weight (53 against 40) are larger, and a ring element holds half as many field elements (γ = 64
against 128), so the same *N* takes twice the ring elements.

**The choice of φ.** With φ = 8, *M* ≈ 5.80, the same count, one attempt plus 4.80 times an attempt,
gives 61.80 ms, 154.5 ms, 394.6 ms at 100 bits and 126.8 ms, 265.8 ms, 900.9 ms at 128 bits for
2<sup>16</sup>, 2<sup>18</sup> and 2<sup>20</sup> coefficients on the EPYC Milan with this
version's times, against 27.25 ms, 67.52 ms, 179.6 ms and 55.98 ms, 117.1 ms, 396.9 ms for φ = 16,
for sets 0 to 2.1% smaller
([docs/parameters.md](https://github.com/etairi/kafes/blob/main/jindo/docs/parameters.md)). That is
an estimate, which takes an attempt with narrower masks to cost the same, not a measurement.

**Run to run.** For 0.1.1 on the EPYC Milan, two earlier pairs of runs at 2<sup>20</sup>
coefficients, of 0.1.0 and of a build without the IFMA kernel (which does not run there), gave
commitments of 870 and 911 ms against 414 and 435 ms with `P128K4` and of 1.449 and 1.576 s
against 713 and 737 ms with `P255K8`, attempts of 76 to 79 ms and 171 to 174 ms, and
verifications within 4% of its tables'. An attempt is the difference of two medians, so it
carries the noise of both. For this version, on the loaded EPYC Milan, the medians of the three
rounds at the reference's parameters varied by up to 4% for a commitment, 3% for a proof of one
attempt and 8% for a verification (by up to 10%, 6% and 25% in an earlier session of three
rounds, whose medians are within 2.5% of these), and the reference's two-attempt proofs by up to
33%. On the other machines the medians of the three rounds of each
build agreed within 3.3%, and the reference's within 4.0%. On two instances of the Neoverse V2, a
run before this version's last change and the one of the tables, the reference's medians differed by
up to 6%.

## Against the reference implementation

The reference implementation is [ringo-snark](https://github.com/sp301415/ringo-snark) at commit
`3067427`, in Go, whose package `jindo` implements the scheme. It ran on the machines above, built
with Go 1.27.5 (the official build, with its default `GOAMD64=v1` on x86-64), on one thread
(`GOMAXPROCS=1`) of the core that kafes-jindo's runs took, alternately with them: each round ran
the reference's benchmark, then 20 of its proofs whose attempts it counts, then this version's
benchmarks at the reference's parameters, then 0.1.1's, and three rounds ran on each machine. A
value is the median of the three rounds' values, each of them a median of its round.

The reference has no benchmark of a commitment, a proof and a verification apart at one size, so a
test file added to its package outside this repository, `BenchmarkKafes`, prints every parameter
that `NewParameters` chooses and times `CommitTo`, `EvaluateTo` and `Verify`, 8 iterations each,
with the opening and the proof allocated once before the loop, as its `BenchmarkSingle` does. A
copy of the package with a counter in the rejection loop of `EvaluateTo` times 20 proofs one by one
and counts their attempts, so that the proofs of one attempt and of two can be told apart, as
`prove-1` and `prove-2` do here.

Its parameters for 2<sup>20</sup> coefficients, as it prints them: *d* = 1024, 128 slots, a split
of 16, 64 rows and 8 columns (*m*<sub>0</sub> = 16, *m*<sub>1</sub> = 64 and *n*<sub>0</sub> = 8
here), μ = 4, κ = 3, ν = 4, **t** rounded by 2<sup>40</sup> and **u** by 2<sup>49</sup>, *q* the
product of two primes of 50 bits (100 bits), *q*<sub>*o*</sub> of two of 43 bits (85 bits), σ =
1.2009831886992163 · 10<sup>17</sup> (2<sup>56.74</sup>), challenges of weight 35 and a rate of
rejection *M* = 1.2, over the field of *p* = *b*<sup>8</sup> + 1 with *b* = 3611623616, which is
`P255K8`. Its commitment takes 221,184 bytes and its proof 1,096,142.

kafes-jindo takes the same values as explicit `Choices` (the group `ref` of `benches/jindo.rs`, and
`tests/pinned.rs`), but for the moduli: its relations need the inner Module-SIS bound, 102 bits at
these parameters, below *q*, and the outer one, 87 bits, below *q*<sub>*o*</sub>, which the
reference's moduli are not. It takes *q* of two primes of 51 bits (102 bits) and
*q*<sub>*o*</sub> of two of 44 bits (88 bits), the fewest bits that pass, and ln *M* = 0.183 (*M*
≈ 1.2008). Its commitment takes 239,617 bytes and its proof 1,139,109, 8.3% and 3.9% more.

The comparison is not exact:

- The moduli above. kafes-jindo's products run modulo primes of 51 bits, which its transforms on
  doubles (below 2<sup>51</sup>) and with IFMA (below 2<sup>52</sup>) take, and the bounds that
  they must exceed are its own.
- The masks. The reference rounds continuous Gaussians, drawn by the ziggurat method from an
  AES-CTR stream seeded from the operating system. kafes-jindo draws exact discrete Gaussians
  (kafes-sampling's `WideGaussian`) from SHAKE128 streams keyed by the proof's key, which the
  caller's random source gives, so that a proof is a function of that source.
- The verifier. The reference sums the squares of a norm exactly, takes its integer square root
  and compares that as a double with a bound in doubles. kafes-jindo compares the sums of squares
  with integer bounds and checks line 9 over the integers.
- The opening. The reference commits into an opening allocated once, which the benchmark reuses,
  and which holds the encodings in its rings, the randomness and the inner commitments but not the
  coefficients. kafes-jindo's `commit` returns a new opening each time, which holds a copy of the
  coefficients (128 bytes each, 128 MiB at 2<sup>20</sup>) besides the kept transforms, so the
  copy and the kernel's zeroing and mapping of fresh pages are part of its time.
- The checks. kafes-jindo's `commit` checks that the coefficients are field elements, and `prove`
  checks the opening and, before it returns, the proof's ranges.
- The attempts. Both counts are geometric with a mean of about 1.2, and "prove, expected" is one
  attempt plus 0.2 times an attempt, each from its own implementation's medians. "prove, mean" is
  the mean of the reference's 8 timed proofs and criterion's mean of kafes-jindo's `prove`, whose
  attempts vary. The reference's counted proofs took 1.05 to 1.40 attempts on average per round
  of 20.

On one thread, at the reference's parameters of 2<sup>20</sup> coefficients:

| machine | | commit | prove, one attempt | an attempt | prove, expected | prove, mean | verify |
|---|---|---|---|---|---|---|---|
| EPYC Milan | reference | 589.6 ms | 234.5 ms | 168.5 ms | 268.2 ms | 271.8 ms | 32.45 ms |
| | kafes-jindo | 440.0 ms | 157.8 ms | 112.0 ms | 180.3 ms | 186.1 ms | 13.13 ms |
| | reference ÷ kafes-jindo | 1.34 | 1.49 | 1.51 | 1.49 | 1.46 | 2.47 |
| Xeon Sapphire Rapids | reference | 258.9 ms | 129.2 ms | 88.93 ms | 146.9 ms | 150.9 ms | 17.36 ms |
| | kafes-jindo | 281.8 ms | 100.9 ms | 66.51 ms | 114.2 ms | 115.4 ms | 10.80 ms |
| | reference ÷ kafes-jindo | 0.92 | 1.28 | 1.34 | 1.29 | 1.31 | 1.61 |
| EPYC Genoa | reference | 186.7 ms | 67.89 ms | 48.42 ms | 77.58 ms | 78.75 ms | 14.73 ms |
| | kafes-jindo | 203.1 ms | 84.85 ms | 58.37 ms | 96.57 ms | 98.28 ms | 8.570 ms |
| | reference ÷ kafes-jindo | 0.92 | 0.80 | 0.83 | 0.80 | 0.80 | 1.72 |
| Neoverse V2 | reference | 431.7 ms | 117.8 ms | 78.37 ms | 133.4 ms | 117.9 ms | 19.18 ms |
| | kafes-jindo | 262.4 ms | 113.9 ms | 83.18 ms | 130.6 ms | 132.2 ms | 10.16 ms |
| | reference ÷ kafes-jindo | 1.64 | 1.03 | 0.94 | 1.02 | 0.89 | 1.89 |
| Neoverse N1 | reference | 1.064 s | 329.4 ms | 220.6 ms | 373.5 ms | 411.2 ms | 40.53 ms |
| | kafes-jindo | 531.1 ms | 269.1 ms | 184.1 ms | 306.1 ms | 315.3 ms | 19.36 ms |
| | reference ÷ kafes-jindo | 2.00 | 1.22 | 1.20 | 1.22 | 1.30 | 2.09 |

This version against 0.1.1 at the same parameters, in the same rounds (0.1.1 built with this
version's `benches/jindo.rs`), a cell 0.1.1's median, this version's and their ratio:

| machine | commit | prove, one attempt | an attempt | prove, expected | verify |
|---|---|---|---|---|---|
| EPYC Milan | 611.3 ms → 440.0 ms (1.39×) | 480.6 ms → 157.8 ms (3.05×) | 133.5 ms → 112.0 ms (1.19×) | 507.4 ms → 180.3 ms (2.81×) | 22.34 ms → 13.13 ms (1.70×) |
| Xeon Sapphire Rapids | 371.5 ms → 281.8 ms (1.32×) | 343.8 ms → 100.9 ms (3.41×) | 100.9 ms → 66.51 ms (1.52×) | 364.0 ms → 114.2 ms (3.19×) | 17.54 ms → 10.80 ms (1.62×) |
| EPYC Genoa | 279.5 ms → 203.1 ms (1.38×) | 289.9 ms → 84.85 ms (3.42×) | 85.80 ms → 58.37 ms (1.47×) | 307.1 ms → 96.57 ms (3.18×) | 14.46 ms → 8.570 ms (1.69×) |
| Neoverse V2 | 442.0 ms → 262.4 ms (1.68×) | 376.5 ms → 113.9 ms (3.31×) | 132.6 ms → 83.18 ms (1.59×) | 403.2 ms → 130.6 ms (3.09×) | 17.60 ms → 10.16 ms (1.73×) |
| Neoverse N1 | 970.0 ms → 531.1 ms (1.83×) | 833.9 ms → 269.1 ms (3.10×) | 252.8 ms → 184.1 ms (1.37×) | 884.7 ms → 306.1 ms (2.89×) | 39.61 ms → 19.36 ms (2.05×) |

**Where the reference is faster, and why.** The profiles of both at the reference's parameters on
each machine split the differences: perf at 2,999 samples a second of the processor clock within
kafes-jindo's timed loop, its times here the shares of its median, and Go's CPU profile of the
reference's benchmark, its shares those of its commitments' or proofs' own samples.

- Commitments on the Sapphire Rapids and the Genoa. On the Sapphire Rapids about 23% of
  kafes-jindo's samples, some 65 ms, go to memory that the reference's commitment does not touch:
  the copy and check of the coefficients into the new opening (11%), the kernel's handling of its
  fresh pages (8%) and copies and fills at addresses that the profile does not resolve (5%),
  against about 2% for the reference's allocations and zeroing. Its forward transforms take 24%,
  about 68 ms, against 15% of the reference's samples for its assembly with AVX-512 IFMA, while
  its sums of products (14%, about 39 ms) and encodings (17% with the canonical values, about
  48 ms) take less than the reference's (39% and 30% of its samples). On the Genoa the transforms
  make the difference: 27% of kafes-jindo's samples, about 56 ms, against 16% of the reference's,
  with its sums of products at 15% (about 31 ms) against 33% and its encodings at 20% (about
  42 ms) against 23%. kafes-jindo's transforms with IFMA are the part to improve there, and a
  commitment into an opening that the caller keeps, as the reference's `CommitTo` does, would spare
  the fresh pages. Neither was tried.
- Proofs on the Genoa, and an attempt of Π<sub>Agg</sub> on the Neoverse V2. kafes-jindo's masks
  are exact discrete Gaussians from SHAKE128 streams, so that its proofs are those of 0.1.0 and
  functions of the caller's random source. On the Genoa the Keccak kernel and the squeezing take
  17% of a one-attempt proof's samples (about 14 ms) and the loops of Π<sub>Agg</sub>'s masks and
  aggregates 19%, where the reference's rounded Gaussians from an AES-CTR stream take 8% of its
  proofs' samples. The row sums of Π<sub>Split</sub> in the field's arithmetic take another 14%
  (about 12 ms).

Elsewhere kafes-jindo is faster: on the EPYC Milan and the Neoverse N1 in every operation, on the
Neoverse V2 in all but an attempt of Π<sub>Agg</sub>, which takes 6% longer than the reference's
(its one-attempt and expected proofs 1.02 to 1.03 times faster), and on every machine in
verification, 1.61 to 2.47 times.

No other number of threads was measured.
