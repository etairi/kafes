# kafes-transcript: Performance

Part of the documentation of kafes-transcript, whose
[README](https://github.com/etairi/kafes/blob/main/transcript/README.md) gives the overview.

## Method

`benches/transcript.rs` (criterion 0.8) times each operation on a fresh clone of a transcript:

```sh
cargo bench -p kafes-transcript --bench transcript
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
criterion's 100 samples (its estimate in `estimates.json`).

## Results

| operation | EPYC Milan | Xeon Sapphire Rapids | EPYC Genoa | Neoverse V2 | Neoverse N1 |
|---|---|---|---|---|---|
| `Transcript::new` | 532.9 ns | 395.9 ns | 323.4 ns | 572.5 ns | 487.6 ns |
| `append_message`, 32 bytes | 538.0 ns | 396.7 ns | 334.1 ns | 584.1 ns | 500.1 ns |
| `append_message`, 1 KiB | 3.210 µs | 2.410 µs | 1.937 µs | 3.707 µs | 2.913 µs |
| `append_message`, 64 KiB | 173.7 µs | 131.0 µs | 103.5 µs | 202.8 µs | 158.3 µs |
| `append_u64` | 537.7 ns | 399.0 ns | 331.5 ns | 582.5 ns | 497.2 ns |
| `challenge_seed` (32 bytes) | 552.2 ns | 404.6 ns | 335.2 ns | 589.8 ns | 513.0 ns |
| `challenge_bytes`, 1 KiB | 3.250 µs | 2.403 µs | 1.928 µs | 3.733 µs | 2.947 µs |
| `challenge_u64_below`, *n* = 2<sup>61</sup> − 1 | 542.7 ns | 400.6 ns | 334.3 ns | 586.4 ns | 506.4 ns |

An operation that hashes less than one SHAKE128 block costs one Keccak-f\[1600\] permutation and
the framing, and longer messages and outputs cost one permutation per 168 bytes. The transcript
permutes one state at a time, with the portable permutation, except on the Sapphire Rapids and
the Genoa, where it takes the AVX-512VL kernel with one state of four: kafes-simd's
`docs/performance.md` times both (on the Genoa 255 against 313 ns, on the Sapphire Rapids 320
against 303 ns).
