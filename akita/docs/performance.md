# kafes-akita: Performance

Part of the documentation of kafes-akita, whose
[README](https://github.com/etairi/kafes/blob/main/akita/README.md) gives the overview.

## Method

`benches/akita.rs` (criterion 0.8) times the commitment, the proof and its verification at the
four presets of `Schedule::preset` (100 bits), for polynomials of 2<sup>16</sup>, 2<sup>20</sup>,
2<sup>22</sup> and 2<sup>24</sup> evaluations, built with
`cargo bench -p kafes-akita --bench akita --no-run` and run as

```sh
RAYON_NUM_THREADS=1 taskset -c 61 nice -n 19 <the bench binary> --bench
```

on one thread of one machine:

| | EPYC Milan |
|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs |
| instructions | AVX2, FMA (no AVX-512) |
| system | Linux 7.0 (Ubuntu 24.04) |
| compiler | rustc 1.100.0 |
| core | 61, pinned, at nice 19, which the bench had to itself: the machine's other jobs ran on other cores, and the bench process got 99% of the core over its 36 minutes (`/usr/bin/time`), with at most 3.2 GB resident |

The build is for x86-64-v3 (`.cargo/config.toml`), the release profile (fat LTO, one codegen
unit). The products in the rings take kafes-math's number theoretic transforms, which run with
AVX2 and FMA here, chosen at run time (the bench prints them: `avx2+fma`). The rest of the
crate's arithmetic (the field *E*, the sum-checks, the sparse products by the fold challenges, the
decompositions) and SHAKE128 run in portable code built for x86-64-v3: Akita has no vector
kernels of its own yet.

The evaluations and the point are uniform from a fixed seed, and the matrices come from 32 zero
bytes. The setup (`Akita::new`, the expansion of the matrices) is not timed. Each proof of the
bench is verified once before the measurements. A value is criterion's median of its 10 samples
(the median in its `estimates.json`).

## Results

| *N* | folds | proof | commit | prove | verify |
|---|---|---|---|---|---|
| 2<sup>16</sup> | 3 | 71,987 B | 13.72 ms | 3.516 s | 167.4 ms |
| 2<sup>20</sup> | 4 | 75,300 B | 188.7 ms | 9.001 s | 590.8 ms |
| 2<sup>22</sup> | 5 | 78,020 B | 1.932 s | 23.41 s | 1.942 s |
| 2<sup>24</sup> | 5 | 78,916 B | 8.800 s | 40.77 s | 3.406 s |

Every commitment takes 128 bytes.

**What the times show.** The presets minimize the proof, not the time. Committing takes 188.7 ms
at 2<sup>20</sup> and ten times as long at 2<sup>22</sup>: the roots of 2<sup>22</sup> and
2<sup>24</sup> decompose the evaluations in base 16, eight digits each, where the root of
2<sup>20</sup> takes base 2<sup>11</sup>, three digits, so that the commitment multiplies 8/3
times as many digits by **A** per evaluation. Proving takes 3.6 to 5.4 µs per entry of the
successor witnesses that its folds commit to and check, 2<sup>μ′</sup> entries for each fold in
the layouts of docs/parameters.md: 0.66 million entries at 2<sup>16</sup>, 1.97 million at
2<sup>20</sup>, 6.16 million at 2<sup>22</sup> and 11.40 million at 2<sup>24</sup>, so that a
proof at 2<sup>24</sup> takes 1.74 times as long as one at 2<sup>22</sup> for four times the
evaluations. Its samples spread most at 2<sup>24</sup>, with a standard deviation of 1.61 s
around a mean of 41.48 s. Verifying takes 4.8 to 8.4% of proving: the verifier
evaluates the public weights of every fold's relation by brute force, in time linear in the
witness, where the paper evaluates them by a structured evaluator (its Appendices B and C).

**Run to run.** A first run, stopped after 2<sup>20</sup> to give each measurement a time of its
own, gave criterion's point estimates 0.3 to 3.9% below these at 2<sup>16</sup> and
2<sup>20</sup>, with builds running on other cores during part of it.

No other machine and no other number of threads were measured.
