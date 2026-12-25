# kafes-sampling: Performance

Part of the documentation of kafes-sampling, whose
[README](https://github.com/etairi/kafes/blob/main/sampling/README.md) gives the overview.

## Method

`benches/sampling.rs` (criterion 0.8) times the stream, the samplers and the expansion of
matrices, each drawing from a `ShakePrg` of a fixed seed:

```sh
cargo bench -p kafes-sampling --bench sampling
```

on one thread of each of five machines:

| | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs | Intel Xeon Platinum 8481C, a virtual machine with 8 vCPUs | AMD EPYC 9B14, a virtual machine with 8 vCPUs | Arm Neoverse V2 (CPU part 0xd4f), a virtual machine with 8 vCPUs | Ampere Altra, Neoverse N1 (CPU part 0xd0c), a virtual machine with 8 vCPUs |
| instructions | AVX2, FMA | AVX-512 with IFMA | AVX-512 with IFMA | NEON, SHA3, SVE2 | NEON |
| system | Linux 7.0 | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) |
| compiler | rustc 1.100.0 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 |
| core | 62, kept free of the machine's other jobs (a load average of about 240 on the others) | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle |

On x86-64 the build is for x86-64-v3 (`.cargo/config.toml`), the release profile (fat LTO, one
codegen unit), and on AArch64 for the target's baseline. A value is the median of
criterion's 100 samples, 20 for the matrices (its estimate in `estimates.json`).

## Results

| benchmark | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| `ShakePrg::new` | 562.3 ns | 434.9 ns | 350.8 ns | 583.2 ns | 516.3 ns |
| the first 168 bytes of a stream (the block that `ShakePrg::new` computes) | 28.00 ns | 18.70 ns | 19.60 ns | 16.70 ns | 34.40 ns |
| 64 KiB of a stream | 183.3 µs | 135.4 µs | 108.7 µs | 207.5 µs | 163.6 µs |
| 4096 residues uniform modulo 2<sup>32</sup> − 99 (`uniform_mod_q`) | 100.4 µs | 74.09 µs | 58.27 µs | 114.1 µs | 96.47 µs |
| 4096 residues uniform modulo 2<sup>62</sup> − 57 | 100.5 µs | 73.83 µs | 58.11 µs | 114.0 µs | 96.36 µs |
| 4096 integers of {−1, 0, 1} (`short`, β = 3) | 144.8 µs | 110.7 µs | 88.45 µs | 156.2 µs | 132.8 µs |
| 4096 integers of [−2<sup>17</sup> + 1, 2<sup>17</sup> − 1] (`boxed`) | 99.13 µs | 74.07 µs | 58.91 µs | 112.5 µs | 97.06 µs |
| 4096 samples of *D*<sub>ℤ,1</sub> (`gaussian`) | 592.4 µs | 456.7 µs | 357.7 µs | 638.9 µs | 540.7 µs |
| 4096 samples of *D*<sub>ℤ,4</sub> | 523.6 µs | 419.9 µs | 323.2 µs | 538.1 µs | 476.0 µs |
| 4096 samples of *D*<sub>ℤ,16</sub> | 548.1 µs | 451.3 µs | 342.9 µs | 538.7 µs | 494.8 µs |
| 4096 samples of *D*<sub>ℤ,65536</sub> (`WideGaussian`) | 686.0 µs | 532.9 µs | 429.7 µs | 668.0 µs | 620.3 µs |
| a challenge of the ℓ<sub>1</sub> ball, *d* = 64, ω = 128 (`L1Ball::sample`) | 11.00 µs | 8.814 µs | 6.951 µs | 8.763 µs | 9.391 µs |
| a mask and one rejection step, *N* = 4096 (`rej::mask`, `rej::rej`) | 115.9 µs | 85.80 µs | 70.74 µs | 122.4 µs | 111.5 µs |
| a 4 × 4 matrix over ℤ<sub>*q*</sub>\[*X*\]/(*X*<sup>64</sup> + 1), *q* = 2<sup>62</sup> − 57 (`matrix::expand`) | 14.52 µs | 7.809 µs | 6.399 µs | 17.24 µs | 30.23 µs |
| a 16 × 16 matrix | 231.8 µs | 112.1 µs | 105.2 µs | 279.6 µs | 487.7 µs |

A stream permutes one state per block of 168 bytes (kafes-simd's `docs/performance.md`), and the
samplers read it: a uniform sampler one 64-bit word per try, the ternary sampler a 2-bit draw kept
with probability 3/4, and a Gaussian sample four words per try and its rank in the table. The
matrices squeeze the streams of eight entries at a time (`ShakePrgLanes`), with the kernels of
kafes-simd: two states a register on the Neoverse V2, four or eight with AVX2 and AVX-512 on the
x86-64 processors, and one at a time on the Neoverse N1, where the portable permutation is the
fastest. A 16 × 16 matrix takes 6.4 to 7.1 ns per coefficient with AVX-512, 14 ns with AVX2, 17 ns
on the Neoverse V2 and 30 ns on the Neoverse N1.
