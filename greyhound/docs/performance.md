# kafes-greyhound: Performance

Part of the documentation of kafes-greyhound, whose
[README](https://github.com/etairi/kafes/blob/main/greyhound/README.md) gives the overview.

## Method

`benches/greyhound.rs` (criterion 0.8) times the parameter rule, the setup, commitments, proofs
and verification at five degrees and moduli, at 128 bits, and the tail:

```sh
cargo bench -p kafes-greyhound --bench greyhound
```

| | |
|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs |
| vector instructions | AVX2 and FMA: kafes-math's transforms in `avx2+fma`. jali's vector kernels need AVX-512 and do not run here |
| system | Linux 7.0 (x86-64) |
| compiler | rustc 1.100.0 with `-C target-cpu=native` (`.cargo/config.toml`), the release profile (fat LTO, one codegen unit) |
| dependencies | jali 0.4.1 with its default features (`simd`, `zeroize`) and `parallel` |
| threads | one (`RAYON_NUM_THREADS=1`), at `nice -n 19` |
| load | the machine ran other jobs, at a load average of 127 to 137 on its 128 vCPUs |

A value is criterion's estimate, the middle of its confidence interval, from 10 samples. The
polynomials have uniform coefficients from a fixed seed, the point is *x* = 43, the level
`Security::bits128()` and the seed of the matrices 32 zero bytes. Greyhound and jali divide their
work among Rayon's threads, and this file measures one: more threads were not measured on this
machine. The other tables come from `examples/greyhound.rs`, one run each, so differences of
about 10% between their rows are within the noise of the loaded machine.

## Results

| degree | *q* | rule | setup | commit | prove | verify | commitment | proof |
|---|---|---|---|---|---|---|---|---|
| 2<sup>12</sup> | 2<sup>32</sup> − 99 | 288.4 ms | 6.14 ms | 3.25 ms | 103.1 ms | 65.8 ms | 1,280 B | 42,159 B |
| 2<sup>16</sup> | 2<sup>32</sup> − 99 | 980.7 ms | 29.3 ms | 19.6 ms | 616.0 ms | 302.7 ms | 1,536 B | 57,588 B |
| 2<sup>20</sup> | 2<sup>32</sup> − 99 | 1.441 s | 150.2 ms | 208.7 ms | 1.934 s | 1.017 s | 1,792 B | 64,830 B |
| 2<sup>16</sup> | 2<sup>48</sup> − 59 | 1.509 s | 29.0 ms | 19.7 ms | 708.9 ms | 327.1 ms | 1,536 B | 60,343 B |
| 2<sup>16</sup> | 2<sup>62</sup> − 171 | 1.054 s | 26.4 ms | 17.0 ms | 653.6 ms | 283.2 ms | 1,984 B | 66,506 B |

The rule is `Params::derive`, which runs jali's planner for each expansion factor that it
predicts. The setup is `PublicParams::with_params` (the matrices) and `prover_key` (*A* in the
transform domain), so that `PublicParams::new` takes the sum of the two. Stored parameters
(`Params::to_bytes`) skip the rule. Every proof took the first attempt. The proof's length
depends a little on the polynomial through jali's last level, which writes its witness in codes
of its values, and on its statement's bound, the witness's own norm, which is below the rule's
bound: the proofs are from 4.6% smaller to 0.02% larger than the rule's predictions
(`docs/parameters.md`).

**Where the time goes.** `examples/greyhound.rs` times the phases of a proof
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
SSE2 without AVX2 and FMA, which slows kafes-math's products down most (its
`docs/performance.md`). With `RUSTFLAGS="-C target-cpu=x86-64"` on the same machine, at degree
2<sup>16</sup>, *q* = 2<sup>32</sup> − 99 and 128 bits:

| | baseline | `-C target-cpu=native` |
|---|---|---|
| commit | 350.5 ms | 19.6 ms |
| prove | 1.274 s | 616.0 ms |
| verify | 591.1 ms | 302.7 ms |

Committing, which is products in *R*<sub>*q*</sub>, is 18 times slower. Proving and verifying are
mostly jali's LaBRADOR, and take 2.1 and 2.0 times as long. Build with `-C target-cpu=native`, or
for the processors that the code will run on.

## The tail

One table of 2<sup>16</sup> digits uniform in [−8, 7], *q* = 10916536653611741 (54 bits), λ = 100:
setup 29.8 ms, commit 2.89 ms, prove 156.4 ms, verify 108.3 ms, a commitment of 1,296 B and a
proof of 62,720 B.
