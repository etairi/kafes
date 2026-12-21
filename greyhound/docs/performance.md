# kafes-greyhound: Performance

Part of the documentation of kafes-greyhound, whose
[README](https://github.com/etairi/kafes/blob/main/greyhound/README.md) gives the overview.

## Method

`benches/greyhound.rs` (criterion 0.8) times the setup, commitments, proofs and verification
at five degrees and moduli, and the tail:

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
| load | the machine ran other jobs, at a load average of about 126 on its 128 vCPUs |

A value is criterion's estimate, the middle of its confidence interval, from 10 samples. The
polynomials have uniform coefficients from a fixed seed, the point is *x* = 43, the security rule
`Security::labrador()` and the seed of the matrices 32 zero bytes. Greyhound and jali divide their
work among Rayon's threads, and this file measures one: more threads were not measured on this
machine.

## Results

| degree | *q* | setup | commit | prove | verify | commitment | proof |
|---|---|---|---|---|---|---|---|
| 2<sup>12</sup> | 2<sup>32</sup> − 99 | 3.32 ms | 1.93 ms | 131.2 ms | 69.7 ms | 1,280 B | 50,903 B |
| 2<sup>16</sup> | 2<sup>32</sup> − 99 | 24.0 ms | 12.3 ms | 309.8 ms | 130.3 ms | 1,536 B | 71,297 B |
| 2<sup>20</sup> | 2<sup>32</sup> − 99 | 153.2 ms | 160.5 ms | 1.208 s | 619.0 ms | 1,792 B | 62,003 B |
| 2<sup>16</sup> | 2<sup>48</sup> − 59 | 29.9 ms | 14.2 ms | 24.98 s | 248.0 ms | 3,840 B | 103,170 B |
| 2<sup>16</sup> | 2<sup>62</sup> − 171 | 33.7 ms | 15.4 ms | 726.7 ms | 234.3 ms | 2,480 B | 92,700 B |

The setup is `PublicParams::new` (the parameters and the matrices) and `prover_key` (*A* in the
transform domain). The proof's length depends a little on the polynomial through jali's last
level, which writes its witness in codes of its values.

**Where the time goes.** `examples/greyhound.rs` times the phases of a proof
(`RAYON_NUM_THREADS=1 cargo run --release -p kafes-greyhound --example greyhound -- 16 Q` at
degree 2<sup>16</sup>, one run each):

| *q* | front end | reduction | LaBRADOR proof | verifier's reduction | LaBRADOR verification |
|---|---|---|---|---|---|
| 2<sup>32</sup> − 99 | 5.8 ms | 18.8 ms | 327.7 ms | 11.9 ms | 116.1 ms |
| 2<sup>62</sup> − 171 | 4.4 ms | 14.9 ms | 710.1 ms | 6.7 ms | 210.4 ms |

jali's LaBRADOR proof and its verification take more than 90% of the time on both sides. The
Greyhound front end, its reduction to LaBRADOR's relation and the statement in jali's form take
the rest.

## The expansion factor at 48 bits

At *q* = 2<sup>48</sup> − 59 and degree 2<sup>16</sup> the parameter rule takes the first expansion
factor with ranks of at most 32, *f* = 2: digits of 24 bits, and a witness of norm about
4·10<sup>7</sup>. jali's LaBRADOR proof of that witness took 26.3 s. With *f* = 3
(`Params::with_expansion`, or `GREYHOUND_F=3` in the example) the norm is about 10<sup>5</sup>, and
every measure improves:

| *q* = 2<sup>48</sup> − 59, degree 2<sup>16</sup> | *f* = 2 (the rule) | *f* = 3 |
|---|---|---|
| witness norm | 39,906,682 | 102,720 |
| LaBRADOR proof | 26.35 s | 0.499 s |
| prove in all | 26.37 s | 0.530 s |
| verify | 322 ms | 233 ms |
| commitment | 3,840 B | 1,920 B |
| proof | 97,933 B | 79,769 B |

(`RAYON_NUM_THREADS=1 [GREYHOUND_F=3] cargo run --release -p kafes-greyhound --example greyhound
-- 16 281474976710597`, one run each.) Why jali's prover grows so much with the norm is not
analyzed here. The rule is the reference's, and the paper sets its concrete parameters for
*q* ≈ 2<sup>32</sup>: at larger moduli, compare the expansion factors with `examples/params.rs`
before choosing one (`docs/parameters.md`).

## Built for baseline x86-64

A dependency is built for the target's baseline unless the final build asks for more: for x86-64,
SSE2 without AVX2 and FMA, which slows kafes-math's products down most (its
`docs/performance.md`). With `RUSTFLAGS="-C target-cpu=x86-64"` on the same machine (at a load
average of about 130), at degree 2<sup>16</sup> and *q* = 2<sup>32</sup> − 99:

| | baseline | `-C target-cpu=native` |
|---|---|---|
| commit | 298.2 ms | 12.3 ms |
| prove | 518.1 ms | 309.8 ms |
| verify | 239.6 ms | 130.3 ms |

Committing, which is products in *R*<sub>*q*</sub>, is 24 times slower. Proving and verifying are
mostly jali's LaBRADOR, and take 1.7 and 1.8 times as long. Build with `-C target-cpu=native`, or
for the processors that the code will run on.

## The tail

One table of 2<sup>16</sup> digits uniform in [−8, 7], *q* = 10916536653611741 (54 bits), λ = 100:
setup 31.3 ms, commit 3.92 ms, prove 171.4 ms, verify 105.9 ms, a commitment of 1,296 B and a
proof of 62,720 B.
