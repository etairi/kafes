# kafes-simd: Performance

Part of the documentation of kafes-simd, whose
[README](https://github.com/etairi/kafes/blob/main/simd/README.md) gives the overview.

## Method

`benches/simd.rs` (criterion 0.8) times each kernel next to the portable code:

```sh
cargo bench -p kafes-simd --bench simd
```

| | |
|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs |
| kernels (`kernels()`) | `x4_avx2` only: the processor has AVX2, not AVX-512 |
| system | Linux 7.0 (x86-64) |
| compiler | rustc 1.100.0 with `-C target-cpu=native` (`.cargo/config.toml`), the release profile (fat LTO, one codegen unit) |
| threads | one, at `nice -n 19` |
| load | the machine ran other jobs, at a load average of about 126 on its 128 vCPUs |

A value is criterion's estimate, the middle of its confidence interval, from 100 samples. The
other jobs share the caches and the memory bus, so the numbers are noisier than on an idle
machine.

## Results

| benchmark | portable | kernels |
|---|---|---|
| Keccak-f\[1600\], one state | 417.8 ns | 417.8 ns (the portable code, see below) |
| four states | 1.664 µs | 660 ns (AVX2) |
| eight states | 3.335 µs | 1.300 µs (AVX2, two groups of four) |
| SHAKE128, one lane, 16 blocks of 168 bytes | 6.846 µs | 6.853 µs |
| four lanes, 16 blocks each | 26.81 µs | 11.27 µs (AVX2) |
| eight lanes, 16 blocks each | 53.93 µs | 22.03 µs (AVX2) |
| `keep_below`, one block | 6.05 ns | 5.84 ns (the portable code: no AVX-512F) |

The AVX2 kernel permutes four states in 2.5 times less time than the portable code takes for
them one after another. For one state it is slower than the portable code, so
`keccak_f1600_one` keeps the portable code on processors with AVX2 and without AVX-512VL: the
transcript and every `ShakePrg` stream run on the portable permutation here. `src/lib.rs` records
the single-state timings that set this rule: on an EPYC Genoa, 281 ns in the AVX-512VL kernel
against 540 ns for the portable code, and on an EPYC Milan 872 ns in the AVX2 kernel against
327 ns.

The AVX-512 kernels (eight states with AVX-512F, four with AVX-512VL, `keep_below` with
AVX-512F) need a processor with AVX-512, and the numbers above do not cover them.
