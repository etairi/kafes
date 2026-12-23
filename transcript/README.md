# kafes-transcript

[![crates.io](https://img.shields.io/crates/v/kafes-transcript.svg)](https://crates.io/crates/kafes-transcript)
[![docs.rs](https://docs.rs/kafes-transcript/badge.svg)](https://docs.rs/kafes-transcript)
[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

A framed, domain-separated Fiat-Shamir transcript on SHAKE128, for the
[kafes](https://github.com/etairi/kafes) crates: every operation absorbs its name and its fields
with their lengths, challenges come with a ratchet, forks give independent transcripts for
sub-proofs, an attempt counter serves Fiat-Shamir with aborts, and the 32-byte state can be read
for test vectors. The known answers come from an independent Python implementation on
`hashlib.shake_128`.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited.

```toml
[dependencies]
kafes-transcript = "0.1"
```

## Usage

```rust
use kafes_transcript::Transcript;

// The prover absorbs the statement and its messages, and squeezes challenges.
let mut prover = Transcript::new(b"my-protocol/v1");
prover.append_message(b"statement", b"public input");
prover.append_u64(b"round", 1);
let seed = prover.challenge_seed(b"challenges"); // 32 bytes, for a PRG
let index = prover.challenge_u64_below(b"index", 1000)?; // uniform in [0, 1000)

// The verifier runs the same operations in the same order and gets the same challenges.
let mut verifier = Transcript::new(b"my-protocol/v1");
verifier.append_message(b"statement", b"public input");
verifier.append_u64(b"round", 1);
assert_eq!(verifier.challenge_seed(b"challenges"), seed);
assert_eq!(verifier.challenge_u64_below(b"index", 1000)?, index);
# Ok::<(), kafes_transcript::Error>(())
```

## Security

Every operation hashes the 32-byte state with its name and fields, each framed with its length,
so two different histories reach the same state only through a collision of SHAKE128. The
transcript takes public data only: it is not secret, and it does not run in constant time.
[docs/security.md](https://github.com/etairi/kafes/blob/main/transcript/docs/security.md) gives
the details.

## Performance

An operation on less than one SHAKE128 block takes one Keccak-f[1600] permutation and the framing,
from 323 ns on one thread of an AMD EPYC Genoa to 584 ns on a Neoverse V2, and a 64 KiB message
104 to 203 µs, over five processors from x86-64 with AVX2 or AVX-512 to AArch64.
[docs/performance.md](https://github.com/etairi/kafes/blob/main/transcript/docs/performance.md)
gives every measurement and its method.

## Testing

The known answers come from `tests/fixtures/gen_kat.py`, an independent implementation on Python's
`hashlib.shake_128`.
[docs/testing.md](https://github.com/etairi/kafes/blob/main/transcript/docs/testing.md) lists what
is tested.

## Minimum Rust version

Rust 1.95 (`rust-version`), which CI tests next to the latest stable compiler.

## License

MIT ([LICENSE](https://github.com/etairi/kafes/blob/main/transcript/LICENSE)). The crate lists
the works it is ported from in its [NOTICE](https://github.com/etairi/kafes/blob/main/transcript/NOTICE).
