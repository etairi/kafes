# kafes-jindo: Performance

Part of the documentation of kafes-jindo, whose
[README](https://github.com/etairi/kafes/blob/main/jindo/README.md) gives the overview.

## Method

`benches/jindo.rs` (criterion 0.8) times commitments, proofs and their verification at the
parameter sets of `JindoParams::preset` for polynomials of 2<sup>16</sup>, 2<sup>18</sup> and
2<sup>20</sup> coefficients, at 100 bits with the field `P128K4` (*b* = 2<sup>32</sup> − 80, *k* =
4, 128 bits) and at 128 bits with the field `P255K8` (*b* = 3611623616, *k* = 8, 255 bits):

```sh
RAYON_NUM_THREADS=1 taskset -c 62 nice -n 19 cargo bench -p kafes-jindo --bench jindo
RAYON_NUM_THREADS=1 taskset -c 62 nice -n 19 cargo bench -p kafes-jindo --bench jindo -- '/20$'
```

on one thread of each machine, the second line for 2<sup>20</sup> coefficients alone:

| | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs | Intel Xeon Platinum 8481C, a virtual machine with 8 vCPUs | AMD EPYC 9B14, a virtual machine with 8 vCPUs | Arm Neoverse V2 (CPU part 0xd4f), a virtual machine with 8 vCPUs | Arm Neoverse N1 (Ampere Altra, CPU part 0xd0c), a virtual machine with 8 vCPUs |
| instructions | AVX2, FMA (no AVX-512) | AVX-512 with IFMA | AVX-512 with IFMA | NEON, SHA3, SVE2 | NEON |
| system | Linux 7.0 (Ubuntu 24.04) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) |
| compiler | rustc 1.100.0 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 |
| core | 62, pinned, at nice 19, with the machine's other jobs on other cores or in the idle scheduling class (a load average of about 220 on the others) | 1 of 8, pinned, the others idle | 1 of 8, pinned, the others idle | 1 of 8, pinned, the others idle | 1 of 8, pinned, the others idle |

The build is for x86-64-v3 on x86-64 (`.cargo/config.toml`) and for the baseline on AArch64, with
the release profile (fat LTO, one codegen unit). The transforms of the rings (`src/ntt.rs`) and
their sums of products (`src/rns.rs`) run in `kafes_simd::vectorize`, compiled for the
processor's widest vector instructions, chosen at run time: the bench prints them (`avx2+fma` on
the EPYC Milan, `avx512` on the Sapphire Rapids and the Genoa, `neon`, the build's, on the
AArch64 processors). The sums of products for primes below 2<sup>52</sup> take AVX-512 IFMA on the
Sapphire Rapids and the Genoa. The masks' SHAKE128 streams are squeezed eight at a time by
kafes-simd's Keccak kernels (four states at once with AVX2, eight with AVX-512, two with NEON on
the Neoverse V2, one at a time on the Neoverse N1, kafes-simd's choices). The rest of the crate's
arithmetic (the field, the encoding, the rounding and the exact norms), the Gaussian sampler and
the other SHAKE128 streams run in portable code built for the target.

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

The times of this version on one thread of the EPYC Milan:

| level | field | *N* | commit | prove, mean | prove, one attempt | prove, two attempts | an attempt | prove, expected | verify |
|---|---|---|---|---|---|---|---|---|---|
| 100 | `P128K4` | 2<sup>16</sup> | 21.35 ms | 47.81 ms | 28.00 ms | 41.61 ms | 13.61 ms | 47.05 ms | 6.740 ms |
| 100 | `P128K4` | 2<sup>18</sup> | 129.1 ms | 114.6 ms | 78.37 ms | 100.0 ms | 21.67 ms | 108.7 ms | 11.22 ms |
| 100 | `P128K4` | 2<sup>20</sup> | 432.9 ms | 399.0 ms | 238.5 ms | 333.6 ms | 95.10 ms | 371.7 ms | 16.07 ms |
| 128 | `P255K8` | 2<sup>16</sup> | 52.59 ms | 89.56 ms | 54.97 ms | 80.31 ms | 25.34 ms | 90.45 ms | 9.790 ms |
| 128 | `P255K8` | 2<sup>18</sup> | 199.8 ms | 200.9 ms | 135.3 ms | 180.8 ms | 45.40 ms | 198.9 ms | 16.02 ms |
| 128 | `P255K8` | 2<sup>20</sup> | 736.2 ms | 815.4 ms | 503.6 ms | 677.4 ms | 173.7 ms | 746.9 ms | 24.77 ms |

"prove, expected" is one attempt plus 1.40 times "an attempt". The means of `prove`, over 55 to
440 proofs each, agree with it within 1.8 standard errors of criterion's 10 samples, whose standard
deviations are 9 to 24% of the mean, as geometric attempts let expect: the 8 proofs per size that
the bench prints took 1 to 13 attempts, 2.52 on average over the 48, the same attempts as with
0.1.0, whose proofs are the same.

**This version against 0.1.0.** The two builds alternated in one session on each machine, each
run of each build all of the benchmarks of 2<sup>20</sup> coefficients, and a cell is 0.1.0's
median, this version's and their ratio:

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

On the EPYC Milan the runs are those of the table above and one of 0.1.0 just before them, of
every size, and on the other machines the second of two pairs of runs. On the Sapphire Rapids and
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
- This version, commit: the sums of products of the matrices' rows 19%, the transforms 17%, the
  encoding 11%, memory copies and page faults 14% (much of it the opening's copy of the
  coefficients, 128 bytes each), SHAKE128 5% (the blinders, the randomness and the program's
  own polynomial), and the rounding 2%.
- This version, prove: the Gaussian masks 22% (the Keccak kernel 9%), the transforms 15%, the
  encoding 12%, the products of the mask's commitment 11% and the aggregates 9%, the row sums
  of Π<sub>Split</sub> 6% and the checks of the opening 4%.
- This version, verify: the products by **A**, **B**′ and **D** 19%, the transcript 14%, the
  conversions of the proof's integers into the rings 11%, the products by sparse challenges 6%
  in the rings and 5% in ℤ<sub>*p*</sub>\[*X*\]/(*X*<sup>γ</sup> − *b*) (line 10), and line 9
  6%.

These are inclusive shares, which overlap (a function's share holds those of what it calls).

**What the times show.** On the EPYC Milan, against the run of 0.1.0 of every size just before the
table's, a commitment takes 2.0 to 3.1 times less time (the most at 2<sup>16</sup> coefficients), an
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
gives 93.33 ms, 182.4 ms, 695.0 ms at 100 bits and 176.6 ms, 353.3 ms, 1.338 s at 128 bits for
2<sup>16</sup>, 2<sup>18</sup> and 2<sup>20</sup> coefficients on the EPYC Milan, against 47.05 ms,
108.7 ms, 371.7 ms and 90.45 ms, 198.9 ms, 746.9 ms for φ = 16, for sets 0 to 2.1% smaller
([docs/parameters.md](https://github.com/etairi/kafes/blob/main/jindo/docs/parameters.md)). That is
an estimate, which takes an attempt with narrower masks to cost the same, not a measurement.

**Run to run.** On the EPYC Milan two earlier pairs of runs at 2<sup>20</sup> coefficients,
of 0.1.0 and of the build without the IFMA kernel (which does not run there), gave commitments of
870 and 911 ms against 414 and 435 ms with `P128K4` and of 1.449 and 1.576 s against 713 and
737 ms with `P255K8`, attempts of 76 to 79 ms and 171 to 174 ms for this version, and
verifications within 4% of the tables'. An attempt is the difference of two medians, so it
carries the noise of both. On the other machines the medians of the two runs of each build agreed
within 4%.

No other number of threads was measured.
