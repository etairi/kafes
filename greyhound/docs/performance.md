# kafes-greyhound: Performance

Part of the documentation of kafes-greyhound, whose
[README](https://github.com/etairi/kafes/blob/main/greyhound/README.md) gives the overview.

## Method

`benches/greyhound.rs` (criterion 0.8) times the parameter rule, the setup, commitments, proofs and
verification at five degrees and moduli, at 128 bits, and the tail:

```sh
cargo bench -p kafes-greyhound --bench greyhound
```

on one thread (`RAYON_NUM_THREADS=1`) of each of five machines:

| | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| processor | AMD EPYC 7B13, a virtual machine with 8 vCPUs | Intel Xeon Platinum 8481C, a virtual machine with 8 vCPUs | AMD EPYC 9B14, a virtual machine with 8 vCPUs | Arm Neoverse V2 (CPU part 0xd4f), a virtual machine with 8 vCPUs | Ampere Altra, Neoverse N1 (CPU part 0xd0c), a virtual machine with 8 vCPUs |
| instructions | AVX2, FMA | AVX-512 with IFMA | AVX-512 with IFMA | NEON, SHA3, SVE2 | NEON |
| system | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) |
| compiler | rustc 1.101.0 | rustc 1.101.0 | rustc 1.101.0 | rustc 1.101.0 | rustc 1.101.0 |
| core | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle |

On x86-64 the build is for x86-64-v3 (`.cargo/config.toml`), the release profile (fat LTO, one
codegen unit), and on AArch64 for the target's baseline, with jali-labrador 0.5.0 and its default
features (`simd`, `zeroize`) and `parallel`. jali-labrador chooses its vector kernels at run time:
those for AVX-512 on the Sapphire Rapids and the Genoa, for AVX2 on the EPYC Milan and for NEON on
the two AArch64 processors. A value is the median of criterion's 10 samples (its estimate in
`estimates.json`) in the second of two runs, each after a run of the same code with jali 0.4.1
(version 0.2.2's LaBRADOR, compared below). The polynomials have uniform coefficients from a fixed
seed, the point is *x* = 43, the level `Security::bits128()` and the seed of the matrices 32 zero
bytes. Greyhound and jali-labrador divide their work among Rayon's threads, and this file measures
one.

## Results

The parameters and the sizes of commitments and proofs are the same on every machine: 1,280 B and
42,159 B at degree 2<sup>12</sup>, 1,536 B and 57,588 B at 2<sup>16</sup>, 1,792 B and 64,830 B at
2<sup>20</sup> (32-bit *q*), 1,536 B and 60,343 B at 48 bits, 1,984 B and 66,506 B at 62 bits. On
every machine the tests also find the pinned digests of proofs at fixed inputs
(`tests/greyhound.rs`), the same bytes, and on the EPYC Milan, the Genoa and the Neoverse V2 they
find them without jali-labrador's kernels too (`JALI_SCALAR`).

| degree, *q* | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| rule, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 213.4 ms | 198.6 ms | 181.0 ms | 160.1 ms | 244.8 ms |
| rule, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 725.3 ms | 677.8 ms | 616.0 ms | 545.9 ms | 830.5 ms |
| rule, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 1.066 s | 995.8 ms | 907.1 ms | 802.4 ms | 1.218 s |
| rule, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 1.133 s | 1.044 s | 959.5 ms | 841.7 ms | 1.274 s |
| rule, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 792.4 ms | 728.4 ms | 670.6 ms | 586.5 ms | 886.1 ms |
| setup, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 2.874 ms | 2.353 ms | 1.991 ms | 2.979 ms | 5.957 ms |
| setup, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 12.54 ms | 9.248 ms | 7.833 ms | 12.72 ms | 26.93 ms |
| setup, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 60.29 ms | 51.13 ms | 44.69 ms | 61.34 ms | 138.3 ms |
| setup, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 12.32 ms | 9.603 ms | 7.867 ms | 14.57 ms | 29.72 ms |
| setup, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 11.92 ms | 8.697 ms | 7.077 ms | 13.76 ms | 28.26 ms |
| commit, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 1.478 ms | 1.573 ms | 1.183 ms | 1.763 ms | 3.289 ms |
| commit, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 11.47 ms | 12.74 ms | 9.783 ms | 14.80 ms | 28.87 ms |
| commit, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 161.9 ms | 183.2 ms | 137.9 ms | 185.0 ms | 368.7 ms |
| commit, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 14.88 ms | 16.24 ms | 12.46 ms | 19.20 ms | 38.60 ms |
| commit, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 12.54 ms | 12.59 ms | 9.453 ms | 16.12 ms | 32.25 ms |
| prove, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 36.07 ms | 39.61 ms | 36.15 ms | 40.44 ms | 64.14 ms |
| prove, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 209.2 ms | 234.2 ms | 207.4 ms | 232.6 ms | 394.0 ms |
| prove, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 652.6 ms | 758.8 ms | 648.5 ms | 783.6 ms | 1.280 s |
| prove, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 255.1 ms | 280.9 ms | 251.8 ms | 255.0 ms | 434.7 ms |
| prove, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 260.8 ms | 282.2 ms | 246.3 ms | 266.6 ms | 456.4 ms |
| verify, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 23.38 ms | 26.05 ms | 25.34 ms | 30.58 ms | 43.73 ms |
| verify, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 108.0 ms | 115.6 ms | 108.8 ms | 136.2 ms | 213.2 ms |
| verify, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 372.6 ms | 418.1 ms | 366.0 ms | 502.1 ms | 710.7 ms |
| verify, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 112.7 ms | 121.5 ms | 113.1 ms | 130.1 ms | 213.8 ms |
| verify, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 95.02 ms | 103.8 ms | 95.94 ms | 118.2 ms | 202.2 ms |

The rule is `Params::derive`, which runs jali-labrador's planner for each expansion factor that it
predicts. The setup is `PublicParams::with_params` (the matrices) and `prover_key` (*A* in the
transform domain), so that `PublicParams::new` takes the sum of the two. Stored parameters
(`Params::to_bytes`) skip the rule. Every proof took the first attempt.

Proving and verifying are mostly jali-labrador's LaBRADOR. With its kernels for AVX2 the EPYC Milan
proves and verifies in 0.86 to 1.06 times the time of the Sapphire Rapids and the Genoa with its
kernels for AVX-512, where with jali 0.4.1 it took 1.5 to 2.0 times theirs. The setup reads the
public matrices eight streams at a time with the Keccak kernels of kafes-simd (version 0.2.0 took
150 ms at degree 2<sup>20</sup> on an EPYC Milan with 128 vCPUs, built for the processor, and
version 0.2.2 81 ms), and the commitments are products of kafes-math, whose transforms take the
processor's widest instructions.

**Where the time goes.** Measured on the EPYC Milan, built with `-C target-cpu=native`, the median
of three runs each: `examples/greyhound.rs` times the phases of a proof (`RAYON_NUM_THREADS=1 cargo
run --release -p kafes-greyhound --example greyhound -- 16 Q 3 LEVEL` at degree 2<sup>16</sup>):

| level | *q* | *f* | front end | reduction | LaBRADOR proof | verifier's reduction | LaBRADOR verification | proof |
|---|---|---|---|---|---|---|---|---|
| 128 | 2<sup>32</sup> − 99 | 7 | 4.7 ms | 11.1 ms | 197 ms | 8.4 ms | 98.5 ms | 57,608 B |
| 128 | 2<sup>48</sup> − 59 | 8 | 5.5 ms | 5.4 ms | 250 ms | 5.8 ms | 107 ms | 60,179 B |
| 128 | 2<sup>62</sup> − 171 | 6 | 4.3 ms | 4.2 ms | 259 ms | 4.3 ms | 94.7 ms | 66,603 B |
| 100 | 2<sup>32</sup> − 99 | 8 | 4.6 ms | 9.1 ms | 179 ms | 6.6 ms | 87.7 ms | 50,835 B |
| 100 | 2<sup>48</sup> − 59 | 7 | 5.0 ms | 3.9 ms | 208 ms | 4.3 ms | 87.1 ms | 53,880 B |
| 100 | 2<sup>62</sup> − 171 | 8 | 5.4 ms | 3.5 ms | 224 ms | 3.7 ms | 92.3 ms | 60,917 B |

jali-labrador's LaBRADOR proof and its verification take 92% to 97% of the time on both sides. The
Greyhound front end, its reduction to LaBRADOR's relation and the statement in jali-labrador's form
take the rest.

## Against jali 0.4.1

Version 0.2.2 took LaBRADOR from jali 0.4.1, whose kernels were for AVX-512 only. The second runs on
jali-labrador over the second runs on jali 0.4.1 (the same code, with keccak 0.2.2 in `Cargo.lock`),
the least and the largest ratio of the five degrees and moduli:

| machine | prove | verify | the tail: prove | the tail: verify |
|---|---|---|---|---|
| EPYC Milan (AVX2) | 0.48 to 0.55 | 0.45 to 0.52 | 0.51 | 0.49 |
| Xeon Sapphire Rapids (AVX-512) | 0.88 to 0.97 | 0.79 to 0.98 | 0.91 | 0.89 |
| EPYC Genoa (AVX-512) | 0.90 to 0.98 | 0.84 to 0.97 | 0.94 | 0.90 |
| Neoverse V2 (NEON) | 0.37 to 0.43 | 0.43 to 0.53 | 0.40 | 0.46 |
| Neoverse N1 (NEON) | 0.32 to 0.36 | 0.35 to 0.40 | 0.33 | 0.36 |

The rule and the commitments, and the tail's setup and commitments, take within 5% of their times on
jali 0.4.1, and the setup within 7% but on the EPYC Milan, where it takes 4% to 15% longer:
kafes-simd permutes single Keccak states with the keccak crate, and keccak 0.2.3 and later, which
jali-core needs (0.2.4 here), choose their kernel for AVX2 on that processor at run time in place of
their portable code, built for x86-64-v3. The first and second runs of each version prove and verify
within 4% of each other.

## The expansion factor

Measured on the EPYC Milan, built with `-C target-cpu=native`, the median of three runs each. The
rule takes the factor of the smallest predicted proof, not the fastest. At degree 2<sup>16</sup> and
*q* = 2<sup>32</sup> − 99 the two differ (`GREYHOUND_F=f` in the example, and *f* = 2 has no ranks
of at most 32 there at either level). At 128 bits:

| *f* | witness norm | commitment | proof | prove | verify |
|---|---|---|---|---|---|
| 3 | 23,093 | 2,048 B | 69,335 B | 193 ms | 76.2 ms |
| 4 | 11,694 | 1,792 B | 60,184 B | 265 ms | 91.9 ms |
| 5 | 10,741 | 1,792 B | 57,656 B | 211 ms | 97.3 ms |
| 6 | 6,065 | 1,536 B | 58,958 B | 190 ms | 99.8 ms |
| 7 (the rule) | 5,499 | 1,536 B | 57,608 B | 214 ms | 106 ms |
| 8 | 5,351 | 1,536 B | 57,286 B | 238 ms | 127 ms |
| 9 | 5,370 | 1,536 B | 58,415 B | 246 ms | 135 ms |
| 10 | 5,364 | 1,536 B | 58,455 B | 233 ms | 124 ms |
| 11 | 2,181 | 1,280 B | 57,439 B | 222 ms | 122 ms |
| 12 | 2,179 | 1,280 B | 58,753 B | 221 ms | 132 ms |
| 13 | 2,184 | 1,280 B | 60,526 B | 243 ms | 137 ms |
| 14 | 2,229 | 1,280 B | 61,608 B | 231 ms | 144 ms |
| 15 | 2,179 | 1,280 B | 62,443 B | 238 ms | 154 ms |
| 16 | 2,124 | 1,280 B | 62,458 B | 248 ms | 156 ms |

At 100 bits:

| *f* | witness norm | commitment | proof | prove | verify |
|---|---|---|---|---|---|
| 3 | 21,466 | 1,536 B | 56,158 B | 253 ms | 72.3 ms |
| 4 | 10,704 | 1,536 B | 53,209 B | 195 ms | 86.3 ms |
| 5 | 9,952 | 1,536 B | 51,646 B | 240 ms | 77.2 ms |
| 6 | 5,528 | 1,280 B | 52,491 B | 193 ms | 95.5 ms |
| 7 | 5,134 | 1,280 B | 50,787 B | 192 ms | 85.2 ms |
| 8 (the rule) | 2,370 | 1,280 B | 50,835 B | 190 ms | 92.7 ms |
| 9 | 2,388 | 1,280 B | 51,276 B | 170 ms | 101 ms |
| 10 | 2,387 | 1,280 B | 52,507 B | 193 ms | 108 ms |
| 11 | 1,990 | 1,024 B | 51,661 B | 178 ms | 102 ms |
| 12 | 1,986 | 1,024 B | 53,544 B | 183 ms | 107 ms |
| 13 | 1,981 | 1,280 B | 54,581 B | 207 ms | 114 ms |
| 14 | 1,999 | 1,280 B | 55,601 B | 200 ms | 118 ms |
| 15 | 1,989 | 1,280 B | 56,474 B | 200 ms | 120 ms |
| 16 | 1,544 | 1,024 B | 56,222 B | 237 ms | 143 ms |

At 2<sup>32</sup> − 99 and 128 bits, *f* = 6 proves in 190 ms and *f* = 3 in 193 ms, against 214 ms
for the rule's *f* = 7, with proofs of 58,958 B and 69,335 B against 57,608 B. At 48 and 62 bits,
and at 100 bits, the rule's factor proves within 17% of the fastest factor's time in these runs (at
48 and 62 bits the example scanned *f* = 3 to 16 as above). Larger factors give smaller norms but
longer witnesses, and LaBRADOR's time grows with the witness. Small factors at large moduli give
norms of millions, which LaBRADOR proves slowly: at 2<sup>48</sup> − 59 and 100 bits, *f* = 2
(witness norm 39,906,699) took 15.7 s to prove, against 220 ms for the rule's *f* = 7. Version 0.1's
rule took *f* = 2 there.

## Against version 0.1.1

Version 0.1.1 took the reference's rule at about 100 bits for the commitments (δ = 1.00444) and 128
bits for jali's levels, with the reference's challenges. Its benchmarks against version 0.2.0's, on
one core of an EPYC Milan with 128 vCPUs (AMD EPYC-Milan Processor, Linux 7.0, rustc 1.100.0), built
with `-C target-cpu=native`, with jali 0.4.1:

| degree | *q* | 0.1.1: commit | prove | verify | proof | 0.2.0 at 128 bits: commit | prove | verify | proof |
|---|---|---|---|---|---|---|---|---|---|
| 2<sup>12</sup> | 2<sup>32</sup> − 99 | 1.93 ms | 131.2 ms | 69.7 ms | 50,903 B | 3.25 ms | 103.1 ms | 65.8 ms | 42,159 B |
| 2<sup>16</sup> | 2<sup>32</sup> − 99 | 12.3 ms | 309.8 ms | 130.3 ms | 71,297 B | 19.6 ms | 616.0 ms | 302.7 ms | 57,588 B |
| 2<sup>20</sup> | 2<sup>32</sup> − 99 | 160.5 ms | 1.208 s | 619.0 ms | 62,003 B | 208.7 ms | 1.934 s | 1.017 s | 64,830 B |
| 2<sup>16</sup> | 2<sup>48</sup> − 59 | 14.2 ms | 24.98 s | 248.0 ms | 103,170 B | 19.7 ms | 708.9 ms | 327.1 ms | 60,343 B |
| 2<sup>16</sup> | 2<sup>62</sup> − 171 | 15.4 ms | 726.7 ms | 234.3 ms | 92,700 B | 17.0 ms | 653.6 ms | 283.2 ms | 66,506 B |

At 32 bits the 128-bit level proves 1.6 to 2.0 times slower and verifies 1.6 to 2.3 times slower
from degree 2<sup>16</sup> on, with proofs 17% to 19% smaller at degrees 2<sup>12</sup> and
2<sup>16</sup> and 4.6% larger at 2<sup>20</sup>. At 48 bits proving is 35 times faster, by the
factor. Its setup, 3.3 to 34 ms in version 0.1.1, did not run jali's planner.

## Built for baseline x86-64

A dependency is built for the target's baseline unless the final build asks for more: for x86-64,
SSE2 without AVX2 and FMA. kafes-math's products and jali-labrador's kernels choose AVX2 or AVX-512
at run time, so committing is as fast in such a build and proving nearly so. On the EPYC Milan, one
thread on 1 of 8 vCPUs, at degree 2<sup>16</sup>, *q* = 2<sup>32</sup> − 99 and 128 bits
(`examples/greyhound.rs`), the median of six runs each:

| | jali-labrador: baseline x86-64 | x86-64-v3 | `-C target-cpu=native` | jali 0.4.1: baseline x86-64 | x86-64-v3 | `-C target-cpu=native` |
|---|---|---|---|---|---|---|
| commit | 12.9 ms | 12.8 ms | 13.0 ms | 13.2 ms | 13.3 ms | 13.0 ms |
| prove | 225 ms | 213 ms | 214 ms | 902 ms | 417 ms | 407 ms |
| verify | 110 ms | 107 ms | 107 ms | 407 ms | 210 ms | 205 ms |

A baseline build proves 6% and verifies 2% slower than one for x86-64-v3. With jali 0.4.1, whose
kernels were for AVX-512 only, it proved and verified half as fast, so version 0.2.2 advised
building for x86-64-v3 or for the processor. Version 0.2.0 committed 18 times slower in a baseline
build.

## The tail

One table of 2<sup>16</sup> digits uniform in [−8, 7], *q* = 10916536653611741 (54 bits), λ = 100, a
commitment of 1,296 B and a proof of 62,720 B:

| the tail, one table of 2<sup>16</sup> digits | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| setup | 18.57 ms | 17.29 ms | 15.21 ms | 14.18 ms | 24.82 ms |
| commit | 1.714 ms | 1.811 ms | 1.323 ms | 2.314 ms | 4.279 ms |
| prove | 56.84 ms | 64.87 ms | 57.59 ms | 60.34 ms | 100.8 ms |
| verify | 37.10 ms | 43.57 ms | 38.05 ms | 42.16 ms | 67.30 ms |

## Threads

On a Genoa with 16 vCPUs (AMD EPYC 9B14, 8 cores with two threads each), `examples/greyhound.rs` at
degree 2<sup>20</sup>, *q* = 2<sup>32</sup> − 99 and 128 bits, the second of two runs, with
`RAYON_NUM_THREADS` threads:

| degree 2<sup>20</sup>, 2<sup>32</sup> − 99 | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|---|
| commit | 134 ms | 73.7 ms | 47.6 ms | 25.2 ms | 30.4 ms |
| prove | 643 ms | 508 ms | 420 ms | 374 ms | 379 ms |
| its LaBRADOR proof | 565 ms | 454 ms | 382 ms | 345 ms | 350 ms |
| verify | 358 ms | 286 ms | 243 ms | 224 ms | 227 ms |
| its LaBRADOR verification | 330 ms | 260 ms | 224 ms | 206 ms | 210 ms |

On 8 threads committing takes 5.3 times less time than on one, but proving only 1.7 times and
verifying 1.6 times: jali-labrador's LaBRADOR, most of both, takes 1.6 times less. On 16 threads,
the cores' second threads included, committing takes 30.4 ms, proving 379 ms and verifying 227 ms.
