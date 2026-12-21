# kafes-transcript: Performance

Part of the documentation of kafes-transcript, whose
[README](https://github.com/etairi/kafes/blob/main/transcript/README.md) gives the overview.

## Method

`benches/transcript.rs` (criterion 0.8) times each operation on a fresh clone of a transcript:

```sh
cargo bench -p kafes-transcript --bench transcript
```

| | |
|---|---|
| processor | AMD EPYC Milan (`lscpu`: AMD EPYC-Milan Processor), a virtual machine with 128 vCPUs |
| Keccak | the portable permutation: `kafes-simd` keeps it for one state on processors without AVX-512VL |
| system | Linux 7.0 (x86-64) |
| compiler | rustc 1.100.0 with `-C target-cpu=native` (`.cargo/config.toml`), the release profile (fat LTO, one codegen unit) |
| threads | one, at `nice -n 19` |
| load | the machine ran other jobs, at a load average of about 126 on its 128 vCPUs |

A value is criterion's estimate, the middle of its confidence interval, from 100 samples.

## Results

| operation | time |
|---|---|
| `Transcript::new` | 531 ns |
| `append_message`, 32 bytes | 530 ns |
| `append_message`, 1 KiB | 3.21 µs |
| `append_message`, 64 KiB | 173.4 µs |
| `append_u64` | 543 ns |
| `challenge_seed` (32 bytes) | 556 ns |
| `challenge_bytes`, 1 KiB | 3.29 µs |
| `challenge_u64_below`, *n* = 2<sup>61</sup> − 1 | 546 ns |

An operation that hashes less than one SHAKE128 block costs one Keccak-f\[1600\] permutation,
418 ns on this machine (`kafes-simd`'s `docs/performance.md`), and the framing. Longer messages
and outputs cost one permutation per 168 bytes: a 64 KiB message takes 391 blocks, about 443 ns
each. On a processor with AVX-512VL the permutation takes the faster four-state kernel.
