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
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs | Intel Xeon Platinum 8481C, a virtual machine with 8 vCPUs | AMD EPYC 9B14, a virtual machine with 8 vCPUs | Arm Neoverse V2 (CPU part 0xd4f), a virtual machine with 8 vCPUs | Ampere Altra, Neoverse N1 (CPU part 0xd0c), a virtual machine with 8 vCPUs |
| instructions | AVX2, FMA | AVX-512 with IFMA | AVX-512 with IFMA | NEON, SHA3, SVE2 | NEON |
| system | Linux 7.0 | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) | Linux 6.1 (Debian 12) |
| compiler | rustc 1.100.0 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 | rustc 1.100.1 |
| core | 62, kept free of the machine's other jobs (a load average of about 240 on the others) | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle | 1 of 8 vCPUs, the others idle |

On x86-64 the build is for x86-64-v3 (`.cargo/config.toml`), the release profile (fat LTO, one
codegen unit), and on AArch64 for the target's baseline. A value is the median of
criterion's 100 samples (its estimate in `estimates.json`). The moduli are 2<sup>32</sup> − 99 and
2<sup>62</sup> − 171, primes ≡ 5 (mod 8).

The products run on the transforms of `fma` and the helpers of `rns`, which
`kafes_simd::vectorize` compiles for the processor's widest instructions, chosen at run time
(`fma::vector_instructions()`, which the bench prints): `avx2+fma` on the EPYC Milan, `avx512` on
the Sapphire Rapids and the Genoa, and `neon` on the two AArch64 processors, which vectorize the
build's code with NEON.

## Results

**Products in *R*<sub>*q*</sub>** (`Ring::mul`, one product):

| product in *R*<sub>*q*</sub> | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| *d* = 64, *q* = 2<sup>32</sup> − 99 | 4.906 µs | 3.614 µs | 3.132 µs | 3.134 µs | 6.174 µs |
| *d* = 256, *q* = 2<sup>32</sup> − 99 | 16.53 µs | 12.79 µs | 10.84 µs | 11.77 µs | 25.07 µs |
| *d* = 1024, *q* = 2<sup>32</sup> − 99 | 69.45 µs | 55.27 µs | 42.92 µs | 49.83 µs | 110.0 µs |
| *d* = 64, *q* = 2<sup>62</sup> − 171 | 7.191 µs | 5.468 µs | 4.471 µs | 4.970 µs | 9.968 µs |
| *d* = 256, *q* = 2<sup>62</sup> − 171 | 27.56 µs | 19.54 µs | 16.22 µs | 19.45 µs | 41.10 µs |
| *d* = 1024, *q* = 2<sup>62</sup> − 171 | 121.6 µs | 101.6 µs | 71.34 µs | 82.66 µs | 177.8 µs |

**Matrix times vector** (2048 products):

| 8 × 256 matrix times a vector, *d* = 64 | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| `mat_vec`, *q* = 2<sup>32</sup> − 99 | 1.734 ms | 1.284 ms | 1.003 ms | 1.650 ms | 2.989 ms |
| `mat_vec_prepared`, *q* = 2<sup>32</sup> − 99 | 493.5 µs | 374.2 µs | 293.0 µs | 401.3 µs | 817.1 µs |
| `mat_vec_short`, *q* = 2<sup>32</sup> − 99 | 1.732 ms | 1.273 ms | 1.004 ms | 1.642 ms | 2.971 ms |
| `mat_vec`, *q* = 2<sup>62</sup> − 171 | 2.743 ms | 1.874 ms | 1.411 ms | 2.862 ms | 5.153 ms |
| `mat_vec_prepared`, *q* = 2<sup>62</sup> − 171 | 715.6 µs | 530.7 µs | 420.4 µs | 641.7 µs | 1.275 ms |
| `mat_vec_short`, *q* = 2<sup>62</sup> − 171 | 1.994 ms | 1.363 ms | 1.040 ms | 1.989 ms | 3.579 ms |

A matrix used more than once (a commitment key) is prepared once (`prepare`): the product then
costs a quarter to a third. With short vectors (digits of absolute value at most 2<sup>7</sup>)
fewer primes suffice, which saves more at 62 bits than at 32.

**Products in pieces** (`ring/pieces-many`): the 8 × 256 matrix times 16 vectors of digits of
absolute value at most 2<sup>7</sup>, given in pieces of 128 entries
(`mat_vec_prepared_pieces_many_with`), the matrix from `prepare_short` (doubles) or from
`prepare_short_words` (32-bit words). Measured with version 0.1.6 on idle virtual machines with 8
vCPUs (the EPYC Milan an EPYC 7B13, the others as above), Linux 6.1 (Debian 12) and rustc 1.101.0:

| 8 × 256 matrix times 16 vectors of digits, in pieces, *d* = 64 | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| `prepare_short`, *q* = 2<sup>32</sup> − 99 | 3.601 ms | 4.001 ms | 2.797 ms | 4.745 ms | 9.404 ms |
| `prepare_short_words`, *q* = 2<sup>32</sup> − 99 | 2.305 ms | 2.522 ms | 1.726 ms | 2.946 ms | 5.719 ms |
| `prepare_short`, *q* = 2<sup>62</sup> − 171 | 3.562 ms | 4.102 ms | 2.889 ms | 4.803 ms | 9.680 ms |
| `prepare_short_words`, *q* = 2<sup>62</sup> − 171 | 3.501 ms | 3.595 ms | 2.482 ms | 4.302 ms | 7.940 ms |

In the word form the products take 0.61 to 0.64 of the doubles' time at 32 bits, where both forms
take two primes. At 62 bits the words take three primes against the doubles' two: 0.82 to 0.89 of
the doubles' time on the four machines with the AVX-512F or NEON kernels of
`kafes_simd::block_products`, while on the EPYC Milan, whose widest kernel is AVX2,
`prepare_short_words` keeps the doubles for such norms, so its two rows there are the same form.
The values are the medians of criterion's 100 samples.

**The NTT, the field and the maps:**

| operation | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| NTT forward, *d* = 64 (`NttPlan`) | 666.3 ns | 601.6 ns | 448.3 ns | 410.8 ns | 996.4 ns |
| NTT inverse, *d* = 64 | 681.3 ns | 610.6 ns | 443.5 ns | 401.8 ns | 1.005 µs |
| NTT forward, *d* = 1024 | 15.66 µs | 13.75 µs | 10.28 µs | 9.542 µs | 55.00 µs |
| NTT inverse, *d* = 1024 | 14.73 µs | 13.68 µs | 10.12 µs | 9.390 µs | 37.75 µs |
| 𝔽<sub>*q*<sup>2</sup></sub> product, *q* = 2<sup>62</sup> − 171 | 14.30 ns | 11.40 ns | 10.20 ns | 7.100 ns | 16.20 ns |
| 𝔽<sub>*q*<sup>4</sup></sub> product | 37.70 ns | 27.00 ns | 24.60 ns | 22.80 ns | 62.70 ns |
| 𝔽<sub>*q*<sup>2</sup></sub> inverse | 411.5 ns | 443.5 ns | 283.6 ns | 328.0 ns | 567.8 ns |
| 𝔽<sub>*q*<sup>4</sup></sub> inverse | 610.3 ns | 556.0 ns | 433.8 ns | 405.1 ns | 778.4 ns |
| 𝔽<sub>*q*<sup>2</sup></sub> Frobenius | 9.000 ns | 7.000 ns | 6.700 ns | 2.200 ns | 3.400 ns |
| 𝔽<sub>*q*<sup>4</sup></sub> Frobenius | 15.50 ns | 11.20 ns | 10.80 ns | 4.300 ns | 7.600 ns |
| ψ, *k* = 4, *d* = 64 (`Subfield`) | 132.8 ns | 101.9 ns | 79.40 ns | 85.50 ns | 162.8 ns |
| Tr<sub>*H*</sub> | 72.30 ns | 75.90 ns | 59.40 ns | 63.70 ns | 101.9 ns |
| *E* (an exact product and the trace) | 7.756 µs | 5.712 µs | 4.679 µs | 5.246 µs | 10.33 µs |
| **G**<sup>−1</sup> of 256 elements, *d* = 64, 4 digits of base 2<sup>8</sup> | 501.3 µs | 349.9 µs | 338.5 µs | 357.4 µs | 516.6 µs |

The NTT of `ntt` (over the first prime of `ntt::NTT_PRIMES`) and the arithmetic of the field are
scalar, with 64-bit products: the Neoverse N1's slower multiplier shows in its NTT. The products of
*R*<sub>*q*</sub> go through the transforms of `fma`, which the vector instructions decide.

## Built for baseline x86-64

A dependency is built for the target's baseline unless the final build asks for more: for x86-64,
SSE2 without AVX2 and FMA, where each fused multiply-add of the build's own code is a library
call. Since this version the transforms and their helpers are compiled for AVX2 or AVX-512 at run
time, so a baseline build multiplies as fast as one for the processor. On the EPYC Milan, core 62,
one thread, each pair from one session (before this version against after):

| benchmark | 0.1.1, `native` | 0.1.1, baseline | now, `native` | now, baseline |
|---|---|---|---|---|
| `Ring::mul`, *d* = 256, *q* = 2<sup>32</sup> − 99 | 16.4 µs | 116.0 µs | 15.9 µs | 16.1 µs |
| `Ring::mul`, *d* = 1024, *q* = 2<sup>32</sup> − 99 | 70.5 µs | 971.5 µs | 76.0 µs | 67.3 µs |
| `Ring::mul`, *d* = 1024, *q* = 2<sup>62</sup> − 171 | 99.8 µs | 1.531 ms | 121.6 µs | 125.1 µs |
| `mat_vec`, *q* = 2<sup>32</sup> − 99 | 1.694 ms | 30.25 ms | 1.703 ms | 1.710 ms |
| `mat_vec_prepared`, *q* = 2<sup>32</sup> − 99 | 478.5 µs | 8.073 ms | 490.1 µs | 485.3 µs |
| `mat_vec`, *q* = 2<sup>62</sup> − 171 | 2.186 ms | 56.92 ms | 2.771 ms | 2.825 ms |

A baseline build of 0.1.1 was 7 to 26 times slower than one for the processor. Now the two take
the same time, within the machine's noise: the columns of 0.1.1 and of this version come from two
sessions on a machine shared with other jobs, and an alternating run of the two versions in one
session gave the same 62-bit products (2.72 and 2.73 ms for `mat_vec`).
