# kafes-math: Performance

Part of the documentation of kafes-math, whose
[README](https://github.com/etairi/kafes/blob/main/math/README.md) gives the overview.

## Method

`benches/math.rs` (criterion 0.8) times the products in *R*<sub>*q*</sub> =
ℤ<sub>*q*</sub>\[*X*\]/(*X*<sup>*d*</sup> + 1), the NTT, the arithmetic of 𝔽<sub>*q*<sup>*k*</sup></sub>,
Hachi's subfield maps and the gadget decomposition, on inputs from a fixed generator:

```sh
cargo bench -p kafes-math --bench math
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
codegen unit), and on AArch64 for the target's baseline. The values are version 0.1.7's, each the
median of criterion's 100 samples (its estimate in `estimates.json`), with a warm-up of 1 s and a
measurement of 2 s, in the second of two runs, alternated with runs of version 0.1.6. The moduli are
2<sup>32</sup> − 99 and 2<sup>62</sup> − 171, primes ≡ 5 (mod 8).

The products run on the transforms of `fma` and the helpers of `rns`, which
`kafes_simd::vectorize` compiles for the processor's widest instructions, chosen at run time
(`fma::vector_instructions()`, which the bench prints): `avx2+fma` on the EPYC Milan, `avx512` on
the Sapphire Rapids and the Genoa, and `neon` on the two AArch64 processors, which vectorize the
build's code with NEON.

## Results

**Products in *R*<sub>*q*</sub>** (`Ring::mul`, one product):

| product in *R*<sub>*q*</sub> | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| *d* = 64, *q* = 2<sup>32</sup> − 99 | 3.639 µs | 3.575 µs | 3.048 µs | 3.111 µs | 6.153 µs |
| *d* = 256, *q* = 2<sup>32</sup> − 99 | 12.75 µs | 12.45 µs | 10.54 µs | 11.83 µs | 24.81 µs |
| *d* = 1024, *q* = 2<sup>32</sup> − 99 | 54.47 µs | 54.46 µs | 42.05 µs | 50.83 µs | 109.0 µs |
| *d* = 64, *q* = 2<sup>62</sup> − 171 | 5.515 µs | 5.355 µs | 4.387 µs | 4.964 µs | 10.03 µs |
| *d* = 256, *q* = 2<sup>62</sup> − 171 | 20.87 µs | 19.35 µs | 15.88 µs | 19.61 µs | 40.82 µs |
| *d* = 1024, *q* = 2<sup>62</sup> − 171 | 89.58 µs | 88.05 µs | 71.65 µs | 84.89 µs | 176.9 µs |

**Matrix times vector** (2048 products):

| 8 × 256 matrix times a vector, *d* = 64 | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| `mat_vec`, *q* = 2<sup>32</sup> − 99 | 1.276 ms | 1.248 ms | 961.9 µs | 1.611 ms | 2.971 ms |
| `mat_vec_prepared`, *q* = 2<sup>32</sup> − 99 | 333.5 µs | 352.6 µs | 256.2 µs | 381.8 µs | 792.4 µs |
| `mat_vec_short`, *q* = 2<sup>32</sup> − 99 | 1.237 ms | 1.235 ms | 960.8 µs | 1.611 ms | 2.944 ms |
| `mat_vec`, *q* = 2<sup>62</sup> − 171 | 2.069 ms | 1.879 ms | 1.391 ms | 2.814 ms | 5.180 ms |
| `mat_vec_prepared`, *q* = 2<sup>62</sup> − 171 | 512.2 µs | 525.6 µs | 379.6 µs | 612.5 µs | 1.321 ms |
| `mat_vec_short`, *q* = 2<sup>62</sup> − 171 | 1.493 ms | 1.328 ms | 1.024 ms | 1.964 ms | 3.615 ms |

A matrix used more than once (a commitment key) is prepared once (`prepare`): the product then
costs a quarter to a third. With short vectors (digits of absolute value at most 2<sup>7</sup>)
fewer primes suffice, which saves more at 62 bits than at 32.

**Products in pieces** (`ring/pieces-many`): the 8 × 256 matrix times 16 vectors of digits of
absolute value at most 2<sup>7</sup>, given in pieces of 128 entries
(`mat_vec_prepared_pieces_many_with`), the matrix from `prepare_short` (doubles) or from
`prepare_short_words` (32-bit words):

| 8 × 256 matrix times 16 vectors of digits, in pieces, *d* = 64 | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| `prepare_short`, *q* = 2<sup>32</sup> − 99 | 3.799 ms | 3.962 ms | 2.802 ms | 4.761 ms | 9.724 ms |
| `prepare_short_words`, *q* = 2<sup>32</sup> − 99 | 2.345 ms | 2.402 ms | 1.714 ms | 2.974 ms | 5.560 ms |
| `prepare_short`, *q* = 2<sup>62</sup> − 171 | 3.677 ms | 3.902 ms | 2.702 ms | 4.823 ms | 9.928 ms |
| `prepare_short_words`, *q* = 2<sup>62</sup> − 171 | 3.431 ms | 3.416 ms | 2.410 ms | 4.316 ms | 8.816 ms |

In the word form the products take 0.57 to 0.62 of the doubles' time at 32 bits, where both forms
take two primes, and 0.88 to 0.93 at 62 bits, where the words take three primes against the doubles'
two. Two runs of the same code differ by up to 17% in these rows.

**The NTT, the field and the maps:**

| operation | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| NTT forward, *d* = 64 (`NttPlan`) | 521.0 ns | 584.6 ns | 442.4 ns | 406.0 ns | 1.011 µs |
| NTT inverse, *d* = 64 | 534.3 ns | 573.9 ns | 446.1 ns | 401.2 ns | 1.019 µs |
| NTT forward, *d* = 1024 | 12.32 µs | 13.49 µs | 10.09 µs | 9.284 µs | 44.93 µs |
| NTT inverse, *d* = 1024 | 12.35 µs | 13.26 µs | 9.877 µs | 9.210 µs | 31.69 µs |
| 𝔽<sub>*q*<sup>2</sup></sub> product, *q* = 2<sup>62</sup> − 171 | 11.42 ns | 11.38 ns | 10.22 ns | 7.016 ns | 16.29 ns |
| 𝔽<sub>*q*<sup>4</sup></sub> product | 29.63 ns | 27.05 ns | 24.76 ns | 22.78 ns | 62.66 ns |
| 𝔽<sub>*q*<sup>2</sup></sub> inverse | 325.0 ns | 443.3 ns | 287.5 ns | 328.1 ns | 576.3 ns |
| 𝔽<sub>*q*<sup>4</sup></sub> inverse | 491.6 ns | 555.6 ns | 433.2 ns | 402.1 ns | 780.2 ns |
| 𝔽<sub>*q*<sup>2</sup></sub> Frobenius | 7.021 ns | 7.027 ns | 6.707 ns | 1.581 ns | 3.427 ns |
| 𝔽<sub>*q*<sup>4</sup></sub> Frobenius | 11.86 ns | 11.38 ns | 10.79 ns | 4.963 ns | 7.527 ns |
| ψ, *k* = 4, *d* = 64 (`Subfield`) | 89.61 ns | 96.12 ns | 81.20 ns | 83.13 ns | 145.7 ns |
| Tr<sub>*H*</sub> | 54.11 ns | 82.12 ns | 64.40 ns | 61.55 ns | 99.06 ns |
| *E* (an exact product and the trace) | 5.785 µs | 5.651 µs | 4.667 µs | 5.176 µs | 10.29 µs |
| **G**<sup>−1</sup> of 256 elements, *d* = 64, 4 digits of base 2<sup>8</sup> | 361.8 µs | 336.9 µs | 317.3 µs | 343.6 µs | 499.1 µs |

The NTT of `ntt` (over the first prime of `ntt::NTT_PRIMES`) and the arithmetic of the field are
scalar, with 64-bit products: the Neoverse N1's slower multiplier shows in its NTT. The products of
*R*<sub>*q*</sub> go through the transforms of `fma`, which the vector instructions decide.

## Built for baseline x86-64

A dependency is built for the target's baseline unless the final build asks for more: for x86-64,
SSE2 without AVX2 and FMA, where each fused multiply-add of the build's own code is a library
call. Since version 0.1.2 the transforms and their helpers are compiled for AVX2 or AVX-512 at run
time, so a baseline build multiplies as fast as one for the processor. One thread on a core of an
EPYC Milan with 128 vCPUs, busy with other jobs (rustc 1.100.0), each pair from one session:

| benchmark | 0.1.1, `native` | 0.1.1, baseline | 0.1.2, `native` | 0.1.2, baseline |
|---|---|---|---|---|
| `Ring::mul`, *d* = 256, *q* = 2<sup>32</sup> − 99 | 16.4 µs | 116.0 µs | 15.9 µs | 16.1 µs |
| `Ring::mul`, *d* = 1024, *q* = 2<sup>32</sup> − 99 | 70.5 µs | 971.5 µs | 76.0 µs | 67.3 µs |
| `Ring::mul`, *d* = 1024, *q* = 2<sup>62</sup> − 171 | 99.8 µs | 1.531 ms | 121.6 µs | 125.1 µs |
| `mat_vec`, *q* = 2<sup>32</sup> − 99 | 1.694 ms | 30.25 ms | 1.703 ms | 1.710 ms |
| `mat_vec_prepared`, *q* = 2<sup>32</sup> − 99 | 478.5 µs | 8.073 ms | 490.1 µs | 485.3 µs |
| `mat_vec`, *q* = 2<sup>62</sup> − 171 | 2.186 ms | 56.92 ms | 2.771 ms | 2.825 ms |

A baseline build of 0.1.1 was 7 to 26 times slower than one for the processor. From 0.1.2 on the
two take the same time, within the machine's noise: the columns of the two versions come from two
sessions on a machine shared with other jobs, and an alternating run of the two in one session gave
the same 62-bit products (2.72 and 2.73 ms for `mat_vec`).

**The word form in such a build.** Version 0.1.6 brought the word form's sums back outside of the
code chosen at run time. On one thread of an EPYC Genoa with 16 vCPUs, the products in pieces above
at *q* = 2<sup>32</sup> − 99 took 3.63 ms in a build for baseline x86-64, against 1.71 ms for
x86-64-v3, and at 2<sup>62</sup> − 171 5.33 ms against 2.42 ms. Version 0.1.7 takes 1.73 ms against
1.72 ms, and 2.51 ms against 2.44 ms.
