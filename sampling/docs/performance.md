# kafes-sampling: Performance

Part of the documentation of kafes-sampling, whose
[README](https://github.com/etairi/kafes/blob/main/sampling/README.md) gives the overview.

## Method

`benches/sampling.rs` (criterion 0.8) times the stream, the samplers and the expansion of
matrices, each drawing from a `ShakePrg` of a fixed seed:

```sh
cargo bench -p kafes-sampling --bench sampling
```

| | |
|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs |
| Keccak | the portable permutation for one stream, and the AVX2 kernel for the lanes of a matrix (`kafes-simd`) |
| system | Linux 7.0 (x86-64) |
| compiler | rustc 1.100.0 with `-C target-cpu=native` (`.cargo/config.toml`), the release profile (fat LTO, one codegen unit) |
| threads | one, at `nice -n 19` |
| load | the machine ran other jobs, at a load average of about 126 on its 128 vCPUs (about 132 for the ternary sampler, measured later) |

A value is criterion's estimate, the middle of its confidence interval, from 100 samples (20 for
the matrices).

## Results

| benchmark | time |
|---|---|
| `ShakePrg::new` | 574 ns |
| the first 168 bytes of a stream (the block that `ShakePrg::new` computes) | 27.1 ns |
| 64 KiB of a stream | 185.9 µs |
| 4096 residues uniform modulo 2<sup>32</sup> − 99 (`uniform_mod_q`) | 102.4 µs |
| 4096 residues uniform modulo 2<sup>62</sup> − 57 | 102.0 µs |
| 4096 integers of {−1, 0, 1} (`short`, β = 3) | 147.8 µs |
| 4096 integers of [−2<sup>17</sup> + 1, 2<sup>17</sup> − 1] (`boxed`) | 102.1 µs |
| 4096 samples of *D*<sub>ℤ,1</sub> (`gaussian`) | 600.1 µs |
| 4096 samples of *D*<sub>ℤ,4</sub> | 527.8 µs |
| 4096 samples of *D*<sub>ℤ,16</sub> | 549.5 µs |
| 4096 samples of *D*<sub>ℤ,65536</sub> (`WideGaussian`) | 692.8 µs |
| a challenge of the ℓ<sub>1</sub> ball, *d* = 64, ω = 128 (`L1Ball::sample`) | 10.97 µs |
| a mask and one rejection step, *N* = 4096 (`rej::mask`, `rej::rej`) | 117.8 µs |
| a 4 × 4 matrix over ℤ<sub>*q*</sub>\[*X*\]/(*X*<sup>64</sup> + 1), *q* = 2<sup>62</sup> − 57 (`matrix::expand`) | 15.40 µs |
| a 16 × 16 matrix | 251.4 µs |

The stream costs about 476 ns per block of 168 bytes, one Keccak-f\[1600\] permutation and the
copy. A uniform sampler reads one 64-bit word per try: 4096 residues take about 25 ns each, and
the ternary sampler, which keeps a 2-bit draw with probability 3/4, about 36 ns. A Gaussian sample
reads four words per try and counts its rank in the table, about 130 to 170 ns. The matrices
expand their entries' streams four at a time with the AVX2 kernel, about 15 ns per coefficient
for the 16 × 16 matrix.
