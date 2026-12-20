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

[`docs/testing.md`](docs/testing.md) lists what is tested and where the known answers come from.

## License

MIT ([LICENSE](LICENSE)). The crate lists the works it is ported from in its [NOTICE](NOTICE).
