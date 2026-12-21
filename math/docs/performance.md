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

| | |
|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs |
| vector instructions (`fma::vector_instructions()`) | `avx2+fma` |
| system | Linux 7.0 (x86-64) |
| compiler | rustc 1.100.0 with `-C target-cpu=native` (`.cargo/config.toml`), the release profile (fat LTO, one codegen unit) |
| threads | one (`RAYON_NUM_THREADS=1`), at `nice -n 19` |
| load | the machine ran other jobs, at a load average of about 126 on its 128 vCPUs |

A value is criterion's estimate, the middle of its confidence interval, from 100 samples. The
moduli are 2<sup>32</sup> − 99 and 2<sup>62</sup> − 171, primes ≡ 5 (mod 8).

The products run on the transforms of `fma`, written so that the compiler vectorizes them: the
build decides their instructions. The numbers here are those of a build for the processor, and
the last section those of a build for baseline x86-64.

## Results

**Products in *R*<sub>*q*</sub>** (`Ring::mul`, one product):

| *d* | *q* = 2<sup>32</sup> − 99 | *q* = 2<sup>62</sup> − 171 |
|---|---|---|
| 64 | 4.81 µs | 7.34 µs |
| 256 | 17.26 µs | 27.79 µs |
| 1024 | 70.91 µs | 126.2 µs |

**An 8 × 256 matrix times a vector** over *d* = 64 (2048 products):

| | *q* = 2<sup>32</sup> − 99 | *q* = 2<sup>62</sup> − 171 |
|---|---|---|
| `mat_vec`, the matrix transformed each time | 1.862 ms | 3.002 ms |
| `mat_vec_prepared`, the matrix in the transform domain (`prepare`) | 478.7 µs | 937.3 µs |
| `mat_vec_short`, digits of absolute value at most 2<sup>7</sup> | 1.777 ms | 2.177 ms |

A matrix that is used more than once (a commitment key) is prepared once: the product then costs
about a quarter at 32 bits and a third at 62. With short vectors fewer primes suffice, which
saves more at 62 bits than at 32.

**The NTT** over the first prime of `ntt::NTT_PRIMES` (`NttPlan`): 732 ns forward and 720 ns
inverse at *d* = 64, 15.66 µs and 15.54 µs at *d* = 1024.

**𝔽<sub>*q*<sup>*k*</sup></sub>** at *q* = 2<sup>62</sup> − 171 (`Fqk`):

| | *k* = 2 | *k* = 4 |
|---|---|---|
| product | 14.7 ns | 39.5 ns |
| inverse | 402 ns | 597 ns |
| Frobenius | 9.5 ns | 15.5 ns |

**Hachi's maps** for *k* = 4 and *d* = 64 at *q* = 2<sup>62</sup> − 171 (`Subfield`): ψ 133 ns,
the trace Tr<sub>*H*</sub> 99.8 ns, and *E* 7.51 µs (an exact product in *R*<sub>*q*</sub> and the
trace).

**Gadget decomposition** (`decompose::g_inv`): 256 elements of *d* = 64 coefficients at
*q* = 2<sup>32</sup> − 99 into 4 digits of base 2<sup>8</sup>, 875 µs.

## Built for baseline x86-64

A dependency is built for the target's baseline unless the final build asks for more. For x86-64
that is SSE2, without AVX2 and FMA: the loops of the transforms vectorize to SSE2 only, each
fused multiply-add is a library call, and `fma::vector_instructions()` reports `none`. Measured on
the same machine with `RUSTFLAGS="-C target-cpu=x86-64"` (at a load average of about 130), one
product in *R*<sub>*q*</sub> takes:

| *d* | *q* = 2<sup>32</sup> − 99, baseline | `native` | *q* = 2<sup>62</sup> − 171, baseline | `native` |
|---|---|---|---|---|
| 64 | 29.94 µs | 4.81 µs | 45.59 µs | 7.34 µs |
| 256 | 146.5 µs | 17.26 µs | 222.5 µs | 27.79 µs |
| 1024 | 1.212 ms | 70.91 µs | 1.906 ms | 126.2 µs |

The baseline build is 6 to 17 times slower, and more so the larger *d*. Until the products get
kernels chosen at run time, build with `-C target-cpu=native`, or for the processors that the
code will run on.
