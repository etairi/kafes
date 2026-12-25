# kafes-greyhound: Performance

Part of the documentation of kafes-greyhound, whose
[README](https://github.com/etairi/kafes/blob/main/greyhound/README.md) gives the overview.

## Method

`benches/greyhound.rs` (criterion 0.8) times the parameter rule, the setup, commitments, proofs
and verification at five degrees and moduli, at 128 bits, and the tail:

```sh
cargo bench -p kafes-greyhound --bench greyhound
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
codegen unit), and on AArch64 for the target's baseline, with jali 0.4.1 and its default features
(`simd`, `zeroize`) and `parallel`. jali's vector kernels need AVX-512: they run on the Sapphire
Rapids and the Genoa. A value is the median of criterion's 10 samples (its estimate in
`estimates.json`). The polynomials have uniform coefficients from a fixed seed, the point is *x* =
43, the level `Security::bits128()` and the seed of the matrices 32 zero bytes. Greyhound and jali
divide their work among Rayon's threads, and this file measures one.

## Results

The parameters and the sizes of commitments and proofs are the same on every machine: 1,280 B and
42,159 B at degree 2<sup>12</sup>, 1,536 B and 57,588 B at 2<sup>16</sup>, 1,792 B and 64,830 B at
2<sup>20</sup> (32-bit *q*), 1,536 B and 60,343 B at 48 bits, 1,984 B and 66,506 B at 62 bits. On
every machine the tests also find the pinned digests of proofs at fixed inputs
(`tests/greyhound.rs`), the same bytes.

| degree, *q* | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| rule, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 281.0 ms | 199.2 ms | 182.7 ms | 160.0 ms | 244.5 ms |
| rule, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 958.0 ms | 678.3 ms | 623.0 ms | 545.5 ms | 829.8 ms |
| rule, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 1.412 s | 997.2 ms | 914.2 ms | 802.7 ms | 1.218 s |
| rule, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 1.497 s | 1.046 s | 959.9 ms | 841.2 ms | 1.271 s |
| rule, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 1.053 s | 729.9 ms | 671.1 ms | 586.6 ms | 885.5 ms |
| setup, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 4.544 ms | 2.379 ms | 2.059 ms | 3.499 ms | 6.029 ms |
| setup, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 19.04 ms | 10.15 ms | 10.42 ms | 15.65 ms | 29.48 ms |
| setup, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 80.67 ms | 49.11 ms | 44.72 ms | 69.46 ms | 128.1 ms |
| setup, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 17.22 ms | 9.591 ms | 8.076 ms | 16.68 ms | 29.50 ms |
| setup, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 16.88 ms | 8.755 ms | 7.322 ms | 16.04 ms | 28.52 ms |
| commit, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 2.054 ms | 1.687 ms | 1.271 ms | 1.825 ms | 3.419 ms |
| commit, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 16.74 ms | 13.13 ms | 10.11 ms | 15.51 ms | 29.26 ms |
| commit, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 201.1 ms | 174.0 ms | 139.4 ms | 192.1 ms | 368.2 ms |
| commit, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 16.34 ms | 16.29 ms | 11.76 ms | 20.25 ms | 38.70 ms |
| commit, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 17.27 ms | 12.83 ms | 9.930 ms | 17.02 ms | 32.17 ms |
| prove, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 90.32 ms | 41.84 ms | 38.17 ms | 94.95 ms | 183.8 ms |
| prove, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 578.9 ms | 241.2 ms | 223.1 ms | 595.5 ms | 1.195 s |
| prove, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 1.866 s | 801.8 ms | 711.7 ms | 2.054 s | 4.050 s |
| prove, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 571.9 ms | 307.2 ms | 275.2 ms | 684.2 ms | 1.375 s |
| prove, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 642.7 ms | 318.4 ms | 275.5 ms | 642.4 ms | 1.277 s |
| verify, 2<sup>12</sup>, 2<sup>32</sup> − 99 | 57.82 ms | 26.54 ms | 26.26 ms | 56.98 ms | 108.8 ms |
| verify, 2<sup>16</sup>, 2<sup>32</sup> − 99 | 299.9 ms | 122.2 ms | 113.8 ms | 280.4 ms | 559.5 ms |
| verify, 2<sup>20</sup>, 2<sup>32</sup> − 99 | 985.3 ms | 442.4 ms | 407.0 ms | 988.4 ms | 1.859 s |
| verify, 2<sup>16</sup>, 2<sup>48</sup> − 59 | 320.8 ms | 150.4 ms | 135.6 ms | 299.4 ms | 616.0 ms |
| verify, 2<sup>16</sup>, 2<sup>62</sup> − 171 | 282.4 ms | 130.1 ms | 110.3 ms | 276.5 ms | 571.3 ms |

The rule is `Params::derive`, which runs jali's planner for each expansion factor that it
predicts. The setup is `PublicParams::with_params` (the matrices) and `prover_key` (*A* in the
transform domain), so that `PublicParams::new` takes the sum of the two. Stored parameters
(`Params::to_bytes`) skip the rule. Every proof took the first attempt.

Proving and verifying are mostly jali's LaBRADOR, whose AVX-512 kernels make them 1.9 to 2.6
times faster on the Sapphire Rapids and the Genoa than on the EPYC Milan. The setup reads the
public matrices eight streams at a time with the Keccak kernels of kafes-simd (version 0.2.0 took
150 ms at degree 2<sup>20</sup> on the EPYC Milan, built for the processor, against 81 ms here),
and the commitments are products of kafes-math, whose transforms take the processor's widest
instructions.

**Where the time goes.** Measured with version 0.2.0 on the EPYC Milan, built with
`-C target-cpu=native`, one run each: `examples/greyhound.rs` times the phases of a proof
(`RAYON_NUM_THREADS=1 cargo run --release -p kafes-greyhound --example greyhound -- 16 Q 1
LEVEL` at degree 2<sup>16</sup>):

| level | *q* | *f* | front end | reduction | LaBRADOR proof | verifier's reduction | LaBRADOR verification | proof |
|---|---|---|---|---|---|---|---|---|
| 128 | 2<sup>32</sup> − 99 | 7 | 10.3 ms | 61.3 ms | 579.9 ms | 44.8 ms | 287.2 ms | 57,608 B |
| 128 | 2<sup>48</sup> − 59 | 8 | 10.7 ms | 38.3 ms | 690.8 ms | 26.3 ms | 338.6 ms | 60,179 B |
| 128 | 2<sup>62</sup> − 171 | 6 | 6.0 ms | 13.4 ms | 637.8 ms | 13.7 ms | 282.0 ms | 66,603 B |
| 100 | 2<sup>32</sup> − 99 | 8 | 8.1 ms | 21.6 ms | 497.9 ms | 21.7 ms | 234.2 ms | 50,835 B |
| 100 | 2<sup>48</sup> − 59 | 7 | 7.1 ms | 14.0 ms | 556.0 ms | 15.8 ms | 256.0 ms | 53,880 B |
| 100 | 2<sup>62</sup> − 171 | 8 | 8.6 ms | 16.9 ms | 583.6 ms | 15.2 ms | 273.0 ms | 60,917 B |

jali's LaBRADOR proof and its verification take 86% to 97% of the time on both sides. The
Greyhound front end, its reduction to LaBRADOR's relation and the statement in jali's form take
the rest.

## The expansion factor

Measured with version 0.2.0 on the EPYC Milan, built with `-C target-cpu=native`, one run each.
The rule takes the factor of the smallest predicted proof, not the fastest. At degree
2<sup>16</sup> and *q* = 2<sup>32</sup> − 99 the two differ (`GREYHOUND_F=f` in the example, one run
each, and *f* = 2 has no ranks of at most 32 there at either level). At 128 bits:

| *f* | witness norm | commitment | proof | prove | verify |
|---|---|---|---|---|---|
| 3 | 23,093 | 2,048 B | 69,335 B | 454 ms | 207 ms |
| 4 | 11,694 | 1,792 B | 60,184 B | 624 ms | 248 ms |
| 5 | 10,741 | 1,792 B | 57,656 B | 557 ms | 253 ms |
| 6 | 6,065 | 1,536 B | 58,958 B | 586 ms | 299 ms |
| 7 (the rule) | 5,499 | 1,536 B | 57,608 B | 604 ms | 306 ms |
| 8 | 5,351 | 1,536 B | 57,286 B | 708 ms | 352 ms |
| 9 | 5,370 | 1,536 B | 58,415 B | 750 ms | 388 ms |
| 10 | 5,364 | 1,536 B | 58,455 B | 676 ms | 388 ms |
| 11 | 2,181 | 1,280 B | 57,439 B | 657 ms | 339 ms |
| 12 | 2,179 | 1,280 B | 58,753 B | 716 ms | 382 ms |
| 13 | 2,184 | 1,280 B | 60,526 B | 749 ms | 390 ms |
| 14 | 2,229 | 1,280 B | 61,608 B | 729 ms | 400 ms |
| 15 | 2,179 | 1,280 B | 62,443 B | 762 ms | 425 ms |
| 16 | 2,124 | 1,280 B | 62,458 B | 778 ms | 439 ms |

At 100 bits:

| *f* | witness norm | commitment | proof | prove | verify |
|---|---|---|---|---|---|
| 3 | 21,466 | 1,536 B | 56,158 B | 549 ms | 202 ms |
| 4 | 10,704 | 1,536 B | 53,209 B | 488 ms | 223 ms |
| 5 | 9,952 | 1,536 B | 51,646 B | 548 ms | 216 ms |
| 6 | 5,528 | 1,280 B | 52,491 B | 535 ms | 260 ms |
| 7 | 5,134 | 1,280 B | 50,787 B | 510 ms | 230 ms |
| 8 (the rule) | 2,370 | 1,280 B | 50,835 B | 524 ms | 260 ms |
| 9 | 2,388 | 1,280 B | 51,276 B | 520 ms | 280 ms |
| 10 | 2,387 | 1,280 B | 52,507 B | 564 ms | 292 ms |
| 11 | 1,990 | 1,024 B | 51,661 B | 539 ms | 283 ms |
| 12 | 1,986 | 1,024 B | 53,544 B | 594 ms | 326 ms |
| 13 | 1,981 | 1,280 B | 54,581 B | 624 ms | 321 ms |
| 14 | 1,999 | 1,280 B | 55,601 B | 668 ms | 352 ms |
| 15 | 1,989 | 1,280 B | 56,474 B | 676 ms | 350 ms |
| 16 | 1,544 | 1,024 B | 56,222 B | 775 ms | 423 ms |

At 2<sup>32</sup> − 99 and 128 bits, *f* = 3 proves in 454 ms against 604 ms for the rule's *f* = 7,
with a proof of 69,335 B against 57,608 B. At 48 and 62 bits, and at 100 bits, the rule's factor
proves within 15% of the fastest factor's time in these runs. Larger factors give smaller norms
but longer witnesses, and jali's time grows with the witness. Small factors at large moduli give
norms of millions, which jali proves slowly: at 2<sup>48</sup> − 59 and 100 bits, *f* = 2 (witness norm
39,906,699) took 26.1 s to prove, against 582 ms for the rule's *f* = 7. Version 0.1's rule took
*f* = 2 there.

## Against version 0.1.1

Version 0.1.1 took the reference's rule at about 100 bits for the commitments (δ = 1.00444) and
128 bits for jali's levels, with the reference's challenges. Its benchmarks, on the same machine
and compiler:

| degree | *q* | 0.1.1: commit | prove | verify | proof | 0.2.0 at 128 bits: commit | prove | verify | proof |
|---|---|---|---|---|---|---|---|---|---|
| 2<sup>12</sup> | 2<sup>32</sup> − 99 | 1.93 ms | 131.2 ms | 69.7 ms | 50,903 B | 3.25 ms | 103.1 ms | 65.8 ms | 42,159 B |
| 2<sup>16</sup> | 2<sup>32</sup> − 99 | 12.3 ms | 309.8 ms | 130.3 ms | 71,297 B | 19.6 ms | 616.0 ms | 302.7 ms | 57,588 B |
| 2<sup>20</sup> | 2<sup>32</sup> − 99 | 160.5 ms | 1.208 s | 619.0 ms | 62,003 B | 208.7 ms | 1.934 s | 1.017 s | 64,830 B |
| 2<sup>16</sup> | 2<sup>48</sup> − 59 | 14.2 ms | 24.98 s | 248.0 ms | 103,170 B | 19.7 ms | 708.9 ms | 327.1 ms | 60,343 B |
| 2<sup>16</sup> | 2<sup>62</sup> − 171 | 15.4 ms | 726.7 ms | 234.3 ms | 92,700 B | 17.0 ms | 653.6 ms | 283.2 ms | 66,506 B |

At 32 bits the 128-bit level proves 1.6 to 2.0 times slower and verifies 1.6 to 2.3 times slower
from degree 2<sup>16</sup> on, with proofs 17% to 19% smaller at degrees 2<sup>12</sup> and
2<sup>16</sup> and 4.6% larger at 2<sup>20</sup>. At 48 bits proving is 35 times faster, by the factor. Its setup, 3.3 to 34 ms in
version 0.1.1, did not run jali's planner.

## Built for baseline x86-64

A dependency is built for the target's baseline unless the final build asks for more: for x86-64,
SSE2 without AVX2 and FMA. kafes-math's products choose AVX2 or AVX-512 at run time, so committing
is as fast in such a build, but jali's LaBRADOR has run-time kernels for AVX-512 only, and its
other code slows down. On the EPYC Milan, core 62, one run each, at degree 2<sup>16</sup>,
*q* = 2<sup>32</sup> − 99 and 128 bits (`examples/greyhound.rs`):

| | baseline x86-64 | x86-64-v3 | `-C target-cpu=native` |
|---|---|---|---|
| commit | 19.8 ms | 19.6 ms | 19.7 ms |
| prove | 1.229 s | 586 ms | 578 ms |
| verify | 558 ms | 295 ms | 287 ms |

On a processor without AVX-512, build for x86-64-v3 (AVX2, FMA and BMI2) or for the processor:
proving and verifying take half the time. Version 0.2.0 committed 18 times slower in a baseline
build.

## The tail

One table of 2<sup>16</sup> digits uniform in [−8, 7], *q* = 10916536653611741 (54 bits), λ = 100,
a commitment of 1,296 B and a proof of 62,720 B:

| the tail, one table of 2<sup>16</sup> digits | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| setup | 25.11 ms | 17.77 ms | 15.76 ms | 16.01 ms | 25.09 ms |
| commit | 2.444 ms | 1.938 ms | 1.378 ms | 2.358 ms | 4.403 ms |
| prove | 150.8 ms | 70.59 ms | 63.17 ms | 150.3 ms | 302.4 ms |
| verify | 100.1 ms | 47.99 ms | 44.11 ms | 91.32 ms | 185.4 ms |

## Threads

On a Genoa with 16 vCPUs (AMD EPYC 9B14, 8 cores with two threads each), `examples/greyhound.rs`
at degree 2<sup>20</sup>, *q* = 2<sup>32</sup> − 99 and 128 bits, the second of two runs, with
`RAYON_NUM_THREADS` threads:

| degree 2<sup>20</sup>, 2<sup>32</sup> − 99 | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|---|
| commit | 136 ms | 73 ms | 48 ms | 24 ms | 38 ms |
| prove | 713 ms | 533 ms | 436 ms | 394 ms | 397 ms |
| its LaBRADOR proof | 600 ms | 473 ms | 399 ms | 364 ms | 368 ms |
| verify | 423 ms | 308 ms | 261 ms | 239 ms | 240 ms |
| its LaBRADOR verification | 378 ms | 282 ms | 241 ms | 222 ms | 223 ms |

On 8 threads committing takes 5.6 times less time than on one, but proving only 1.8 times and
verifying 1.8 times: jali's LaBRADOR, most of both, takes 1.6 and 1.7 times less. On 16 threads, the
cores' second threads included, committing takes 38 ms, proving 397 ms and verifying 240 ms.
