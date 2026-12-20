# kafes-sampling

[![crates.io](https://img.shields.io/crates/v/kafes-sampling.svg)](https://crates.io/crates/kafes-sampling)
[![docs.rs](https://docs.rs/kafes-sampling/badge.svg)](https://docs.rs/kafes-sampling)
[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

Samplers for lattice-based proofs, used by the [kafes](https://github.com/etairi/kafes) crates.

- `prg`: a SHAKE128 PRG with length-framed domain separation (`ShakePrg`).
- `uniform`: exact uniform samplers by rejection, for ranges, ℤ<sub>*q*</sub> and short vectors.
- `l1ball`: exactly uniform challenges from the ℓ<sub>1</sub> ball of ring elements.
- `matrix`: public matrices over *R*<sub>*q*</sub> expanded from a seed, entry by entry.
- `rej`: rejection sampling, uniform variant, with the exact acceptance probability.
- `gauss`: discrete Gaussians over the integers centred at 0, from certified tables.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited.

```toml
[dependencies]
kafes-sampling = "0.1"
```

[`docs/testing.md`](docs/testing.md) lists what is tested and where the known answers come from.

## License

MIT ([LICENSE](LICENSE)). The crate lists the works it is ported from in its [NOTICE](NOTICE).
