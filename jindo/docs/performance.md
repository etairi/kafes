# kafes-jindo: Performance

Part of the documentation of kafes-jindo, whose
[README](https://github.com/etairi/kafes/blob/main/jindo/README.md) gives the overview.

## Method

`benches/jindo.rs` (criterion 0.8) times commitments, proofs and their verification at the
parameter sets of `JindoParams::preset` for polynomials of 2<sup>16</sup>, 2<sup>18</sup> and
2<sup>20</sup> coefficients, at 100 bits with the field `P128K4` (*b* = 2<sup>32</sup> − 80, *k* =
4, 128 bits) and at 128 bits with the field `P255K8` (*b* = 3611623616, *k* = 8, 255 bits):

```sh
RAYON_NUM_THREADS=1 taskset -c 62 cargo bench -p kafes-jindo --bench jindo
```

on one thread of one machine:

| | EPYC Milan |
|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs |
| instructions | AVX2, FMA (no AVX-512) |
| system | Linux 7.0 (Ubuntu 24.04) |
| compiler | rustc 1.100.0 |
| core | 62, pinned, at normal priority, with the machine's other jobs on other cores or in the idle scheduling class (a load average of about 250 on the others) |

The build is for x86-64-v3 (`.cargo/config.toml`), the release profile (fat LTO, one codegen
unit). The products in *R*<sub>*q*</sub> take kafes-math's number theoretic transforms of
`NttPlan`, which are scalar code with no choice of instructions at run time. The instructions that
the bench prints (`avx2+fma`) are those of kafes-math's other transforms, which this version does
not use. The rest of the crate's arithmetic (the field, the encoding, the products by sparse
challenges, the rounding and the exact norms), the Gaussian sampler and SHAKE128 also run in
portable code built for x86-64-v3: Jindo has no vector kernels of its own yet.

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

The times on one thread of the EPYC Milan:

| level | field | *N* | commit | prove, mean | prove, one attempt | prove, two attempts | an attempt | prove, expected | verify |
|---|---|---|---|---|---|---|---|---|---|
| 100 | `P128K4` | 2<sup>16</sup> | 65.96 ms | 95.05 ms | 46.00 ms | 78.80 ms | 32.79 ms | 92.03 ms | 20.94 ms |
| 100 | `P128K4` | 2<sup>18</sup> | 312.7 ms | 266.4 ms | 133.0 ms | 207.5 ms | 74.48 ms | 237.5 ms | 38.60 ms |
| 100 | `P128K4` | 2<sup>20</sup> | 941.7 ms | 709.1 ms | 428.3 ms | 642.3 ms | 213.9 ms | 728.6 ms | 51.98 ms |
| 128 | `P255K8` | 2<sup>16</sup> | 157.3 ms | 207.7 ms | 110.0 ms | 181.5 ms | 71.55 ms | 210.4 ms | 35.75 ms |
| 128 | `P255K8` | 2<sup>18</sup> | 453.4 ms | 526.6 ms | 259.9 ms | 400.1 ms | 140.2 ms | 456.7 ms | 55.82 ms |
| 128 | `P255K8` | 2<sup>20</sup> | 1.611 s | 1.707 s | 1.007 s | 1.492 s | 485.0 ms | 1.688 s | 81.05 ms |

"prove, expected" is one attempt plus 1.40 times "an attempt". The means of `prove`, over 20 to
220 proofs each, agree with it within 1.3 standard errors of criterion's 10 samples, whose standard
deviations are 13 to 34% of the mean, as geometric attempts let expect: the 8 proofs per size that
the bench prints took 1 to 13 attempts, 2.52 on average over the 48.

**What the times show.** Committing takes 2.9 to 4.7 times longer per factor of four in *N*, as
the shapes change with *N*. Verifying grows more slowly, 1.35 to 1.84 times: its products are on
the aggregated **f**<sup>\*</sup>, **r**, **t̂** and **z** (*m*<sub>1</sub> + 1, μ + ν,
μ*n*<sub>0</sub> and *n*<sub>0</sub> ring elements) and on the *m*<sub>0</sub>κ ring elements of
the commitment. An attempt of Π<sub>Agg</sub> (the masks, their commitment, the aggregation over
the *m*<sub>0</sub> sub-polynomials and the rejection sampling) takes about half of a one-attempt
proof at 2<sup>20</sup> coefficients and two thirds at 2<sup>16</sup>, the rest being
Π<sub>Split</sub>, Π<sub>Quad</sub> and the transcript. At 128 bits with the field of 255 bits
each operation costs 1.4 to 2.4 times as much as at 100 bits with the field of 128 bits: μ, κ, ν
and the weight (53 against 40) are larger, and a ring element holds half as many field elements
(γ = 64 against 128), so the same *N* takes twice the ring elements.

**The choice of φ.** With φ = 8, *M* ≈ 5.80, the same count, one attempt plus 4.80 times an
attempt, gives about 203 ms, 491 ms and 1.46 s at 100 bits and 453 ms, 933 ms and 3.34 s at 128
bits for 2<sup>16</sup>, 2<sup>18</sup> and 2<sup>20</sup> coefficients, about twice the times of
φ = 16, for sets 0 to 2.1% smaller
([docs/parameters.md](https://github.com/etairi/kafes/blob/main/jindo/docs/parameters.md)). That
is an estimate, which takes an attempt with narrower masks to cost the same, not a measurement.

**Run to run.** A first run of the same bench without `prove-1` and `prove-2`, on the same core,
gave commit and verify within 5.1% of these values (the second run was slower in commit by 2 to
4.3% at five of the six sizes) and means of `prove` within 0.4 to 9.9%, within their noise.

No other machine and no other number of threads were measured.
