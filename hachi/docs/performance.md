# kafes-hachi: Performance

Part of the documentation of kafes-hachi, whose
[README](https://github.com/etairi/kafes/blob/main/hachi/README.md) gives the overview.

## Method

`benches/hachi.rs` (criterion 0.8) times the rules that pick the choices, commitments, openings
and their verification for multilinear polynomials over 𝔽<sub>*q*<sup>*K*</sup></sub> in 16 and 20
variables, without a tail at the choices of `HachiChoices::derive`, and with the Greyhound tail
at the choices and tail of `GreyhoundTail::derive`:

```sh
cargo bench -p kafes-hachi --bench hachi
```

| | |
|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs |
| vector instructions | AVX2 and FMA: kafes-math's transforms in `avx2+fma`. jali's vector kernels need AVX-512 and do not run here |
| system | Linux 7.0 (x86-64) |
| compiler | rustc 1.100.0 with `-C target-cpu=native` (`.cargo/config.toml`), the release profile (fat LTO, one codegen unit) |
| threads | one (`RAYON_NUM_THREADS=1`), at `nice -n 19` |
| load | the machine ran other jobs, at a load average of about 230 to 270 on its 128 vCPUs |

A value is criterion's estimate, the middle of its confidence interval, from 10 samples. The
polynomials and points are uniform from a fixed seed, the context and the seeds are fixed bytes,
and Greyhound's matrices come from 32 zero bytes. The machine ran at about twice the load of
kafes-greyhound's measurements, so these numbers are slower than an idle machine's and noisier:
differences of 10% to 20% between runs are within that noise.

## Results

Without a tail, at the choices of `HachiChoices::derive`:

| level | *q* | *K* | variables | *d*, *b*, ω, *n*<sub>A</sub> | iterations | rule | commit | prove | verify | commitment | proof |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 128 | 2<sup>32</sup> − 99 | 8 | 16 | 256, 16, 24, 6 | 1 | 1.46 s | 135 ms | 6.48 s | 346 ms | 1,032 B | 540,880 B |
| 128 | 2<sup>32</sup> − 99 | 8 | 20 | 256, 16, 24, 6 | 1 | 1.39 s | 1.34 s | 24.9 s | 1.17 s | 1,032 B | 2,115,088 B |
| 128 | 2<sup>48</sup> − 59 | 4 | 16 | 128, 4, 31, 6 | 1 | 2.20 s | 192 ms | 1.10 s | 372 ms | 776 B | 531,200 B |
| 128 | 2<sup>48</sup> − 59 | 4 | 20 | 128, 16, 31, 6 | 2 | 2.05 s | 1.11 s | 11.8 s | 505 ms | 776 B | 1,074,960 B |
| 100 | 2<sup>32</sup> − 99 | 4 | 16 | 256, 32, 17, 4 | 1 | 1.39 s | 47.3 ms | 2.22 s | 87.6 ms | 1,032 B | 342,064 B |
| 100 | 2<sup>32</sup> − 99 | 4 | 20 | 256, 4, 18, 3 | 2 | 1.33 s | 566 ms | 5.61 s | 467 ms | 1,032 B | 1,061,288 B |

With the Greyhound tail, at the choices and tail of `GreyhoundTail::derive`, whose commitments
differ from the ones above where the choices do (the last column compares the proofs):

| level | *q* | *K* | variables | *d*, *b*, ω, *n*<sub>A</sub> | iterations, last table | rule | commit | prove | verify | commitment | proof | times smaller |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 128 | 2<sup>32</sup> − 99 | 8 | 16 | 256, 8, 23, 4 | 1, 2<sup>21</sup> | 6.15 s | 90.7 ms | 5.22 s | 782 ms | 1,032 B | 82,336 B | 6.6 |
| 128 | 2<sup>32</sup> − 99 | 8 | 20 | 256, 8, 24, 4 | 1, 2<sup>23</sup> | 5.90 s | 971 ms | 19.0 s | 1.69 s | 1,032 B | 87,560 B | 24.2 |
| 128 | 2<sup>48</sup> − 59 | 4 | 16 | 128, 4, 31, 6 | 1, 2<sup>21</sup> | 7.23 s | 207 ms | 2.36 s | 777 ms | 776 B | 80,248 B | 6.6 |
| 128 | 2<sup>48</sup> − 59 | 4 | 20 | 128, 8, 31, 6 | 1, 2<sup>23</sup> | 6.31 s | 1.48 s | 7.69 s | 1.39 s | 776 B | 85,824 B | 12.5 |
| 100 | 2<sup>32</sup> − 99 | 4 | 16 | 128, 4, 22, 6 | 1, 2<sup>21</sup> | 5.25 s | 95.2 ms | 1.66 s | 529 ms | 520 B | 66,440 B | 5.1 |
| 100 | 2<sup>32</sup> − 99 | 4 | 20 | 256, 8, 18, 4 | 1, 2<sup>22</sup> | 4.96 s | 519 ms | 3.91 s | 747 ms | 1,032 B | 72,472 B | 14.6 |

The rules run once per size and modulus: stored choices skip them. `GreyhoundTail::derive` prices
every candidate with Greyhound's sizes and makes the tail's matrices once, for the choices it
takes. Both rules run their candidates in parallel, so with more threads they take less time.

**What the tail changes.** It makes the proofs 5.1 to 24 times smaller, the more so for larger
polynomials, whose iterations stop near the same table size without a tail
(`docs/parameters.md`). Proving is faster with the tail in five of the six cases, since one
iteration and Greyhound's proof of the last table take less time than the iterations that shrink
that table further, and slower at 2<sup>16</sup> variables with *q* = 2<sup>48</sup> − 59 (2.36 s
against 1.10 s). Verification takes longer with the tail, 0.53 to 1.69 s against 0.09 to 1.17 s
without. It adds Greyhound's verifier, whose time is mostly jali's LaBRADOR verification in
kafes-greyhound's own measurements. The split is not measured here.

**128 bits at a 32-bit modulus.** *K* = 8 costs the most without a tail: proving
2<sup>20</sup> variables takes 24.9 s and the proof is 2.1 MB. With the tail, which takes *K* = 8
from kafes-greyhound 0.2.1, it takes 19.0 s and the proof is 88 KB. A 48-bit modulus with *K* = 4
proves the same size in 7.69 s with a proof of 86 KB.

No profile of the phases and no build for baseline x86-64 were measured here. Hachi's arithmetic
runs on kafes-math, so the comparison of kafes-greyhound's `docs/performance.md` (committing 18
times slower and proving 2.1 times slower without `-C target-cpu=native`) indicates the order of
the effect, not its value for Hachi.
