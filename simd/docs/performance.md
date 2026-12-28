# kafes-simd: Performance

Part of the documentation of kafes-simd, whose
[README](https://github.com/etairi/kafes/blob/main/simd/README.md) gives the overview.

## Method

`benches/simd.rs` (criterion 0.8) times each kernel next to the portable code:

```sh
cargo bench -p kafes-simd --bench simd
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
criterion's 100 samples (its estimate in `estimates.json`). The kernels of each process
(`kernels()`, which the bench prints): on the EPYC Milan the four-state AVX2 kernel, on the
Sapphire Rapids and the Genoa the AVX-512 kernels, on the Neoverse V2 the two-state NEON kernel
(without the SHA3 instructions, which are slower there), and on the Neoverse N1 none, as in 0.2.0.

## Results

| benchmark | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| Keccak-f\[1600\], one state, portable | 443.5 ns | 303.3 ns | 312.7 ns | 515.2 ns | 390.7 ns |
| one state, with the process's kernels | 442.4 ns | 320.4 ns | 254.7 ns | 515.3 ns | 391.3 ns |
| four states, portable | 1.712 µs | 1.227 µs | 1.192 µs | 2.060 µs | 1.591 µs |
| four states, kernels | 953.6 ns | 299.8 ns | 244.9 ns | 885.2 ns | 1.593 µs |
| eight states, portable | 3.433 µs | 2.458 µs | 2.382 µs | 4.120 µs | 3.167 µs |
| eight states, kernels | 1.923 µs | 462.1 ns | 489.4 ns | 1.765 µs | 3.169 µs |
| SHAKE128, one lane, 16 blocks of 168 bytes, portable | 7.005 µs | 4.867 µs | 4.900 µs | 8.316 µs | 6.500 µs |
| one lane, kernels | 7.024 µs | 4.885 µs | 4.895 µs | 8.315 µs | 6.505 µs |
| four lanes, 16 blocks each, portable | 27.52 µs | 19.93 µs | 19.45 µs | 33.20 µs | 25.84 µs |
| four lanes, kernels | 9.662 µs | 4.902 µs | 4.009 µs | 14.39 µs | 25.81 µs |
| eight lanes, 16 blocks each, portable | 55.13 µs | 40.23 µs | 38.73 µs | 66.39 µs | 51.37 µs |
| eight lanes, kernels | 19.50 µs | 7.751 µs | 8.291 µs | 28.68 µs | 51.49 µs |
| `keep_below`, one block, portable | 5.700 ns | 4.100 ns | 3.600 ns | 4.100 ns | 8.700 ns |
| `keep_below`, AVX-512F where present | 5.700 ns | 4.900 ns | 4.500 ns | 4.200 ns | 8.700 ns |

**Several states.** The kernels permute eight states 1.8 times faster than the portable code on
the EPYC Milan (AVX2), 5.3 times on the Sapphire Rapids and 4.9 on the Genoa (AVX-512F), and 2.3
on the Neoverse V2 (NEON, two states a register), and SHAKE128 of eight lanes 2.8, 5.2, 4.7 and
2.3 times. On the Neoverse N1 the NEON kernel is slower than the portable code (423 against 399 ns
a state in the tests' timings), and a process keeps the portable code there. On an Apple M4,
outside this table, the timings of the tests give 124 ns a state portable, 106 ns with NEON and
63 ns with the SHA3 instructions, which Apple's processors use.

**Three states (after 0.2.0).** The table's Neoverse V2 column is of 0.2.0's two-state NEON
kernel. The kernel of three states, two with NEON and one in general-purpose registers, a round
of each in turn, took 149 ns a state in the tests' timings on the Neoverse V2 of the table
(rustc 1.100.1), against 224 ns with the two-state NEON kernel, 259 ns with the
SHA3 instructions and 515 ns portable, and a process there takes it, three states at a time, then
two. Variants measured before it on the same machine: the three states with EOR3, RAX1 and BCAX
for θ and χ of the two, 154 ns, four states with two in general-purpose registers, 164 ns, two
pairs with NEON, 225 ns, and the two-state kernel with BCAX for χ alone, 260 ns. The kernel was
not timed on the Neoverse N1, which keeps the portable code.

**The frame of the AVX2 kernel (0.2.3).** Before 0.2.3 the spills of the AVX2 kernel took the
16-byte alignment of the caller's stack, so its time depended on the process. On an idle EPYC 7B13
(an EPYC Milan, a virtual machine with 8 vCPUs), a probe timed `keccak_f1600_with` on four states
on one thread, the median of 7 rounds of 100,000 calls, each process a new run. In 26 processes of
a build for x86-64-v3 it took 443 to 446 ns in 14, 565 to 574 ns in 10 and 730 to 732 ns in 2, and
in 10 of a build for baseline x86-64 438 to 441, 559 to 565 or 903 to 968 ns. Without address
randomization, moving the stack by 16 bytes moved the time between the two lower values. Since
0.2.3 the frame is aligned to 32 bytes: 444 to 451 ns in 6 processes for x86-64-v3 and 438 to 446
ns in 10 for baseline x86-64, against 1,346 to 1,353 ns for the portable code, so the kernel
permutes four states 3.0 times faster than the portable code there. In six processes of each,
before and after in turn, criterion's `keccak/4-states/kernels` took 495 to 744 ns before and 447
to 448 ns after, `keccak/8-states/kernels` 970 to 1,450 ns and 871 to 876 ns, and kafes-greyhound's
`setup/16/62`, which expands its matrices with `Shake128Lanes`, 10.47 to 14.80 ms and 10.49 to
10.62 ms. The EPYC Milan column of the table predates the fix.

**One state.** The transcript and every stream of `ShakePrg` permute one state at a time. The
AVX-512VL kernel with one state of four is faster than the portable code on the Genoa (255
against 313 ns) and a little slower on the Sapphire Rapids (320 against 303 ns), and the AVX2 and
NEON kernels are slower than the portable code for one state, which those processors keep.

**`keep_below`.** The AVX-512F selection took longer than the portable one on both AVX-512
processors (4.9 against 4.1 ns on the Sapphire Rapids, 4.5 against 3.6 ns on the Genoa), so a
process does not use it, and the tests still run it.

**Block products (0.2.4).** `blocks/{portable,kernels}` times `block_products_with` on the
products of a commitment in kafes-math's word form: 8 rows by 16 vectors of 64 coefficients, 16
blocks of eight words each, 1,048,576 products of two words. Measured with version 0.2.4 on idle
virtual machines with 8 vCPUs (the EPYC Milan an EPYC 7B13, the others as above), Linux 6.1
(Debian 12) and rustc 1.101.0, on one core, the median of criterion's 100 samples:

| `blocks`, 1,048,576 products | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| portable | 119.6 µs | 176.8 µs | 108.3 µs | 379.4 µs | 499.2 µs |
| kernels | 86.53 µs | 80.17 µs | 74.55 µs | 111.0 µs | 202.7 µs |

The kernels take 0.29 of the portable loop's time on the Neoverse V2, 0.41 on the N1, 0.45 on the
Sapphire Rapids (AVX-512F), 0.69 on the Genoa (AVX-512F) and 0.72 on the EPYC Milan (AVX2). The
portable loop is the build's code, for x86-64-v3 on the x86-64 machines and for the baseline on
AArch64. In eight new processes of one build on the EPYC Milan the AVX2 kernel's times were within
6% of each other, and its code has no stack moves of vector registers.

**`vectorize` and `vectorize_ifma`** run the loops of other crates: their gains are in the
performance notes of kafes-math and kafes-hachi.
