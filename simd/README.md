# kafes-simd

[![crates.io](https://img.shields.io/crates/v/kafes-simd.svg)](https://crates.io/crates/kafes-simd)
[![docs.rs](https://docs.rs/kafes-simd/badge.svg)](https://docs.rs/kafes-simd)
[![CI](https://github.com/etairi/kafes/actions/workflows/ci.yml/badge.svg)](https://github.com/etairi/kafes/actions/workflows/ci.yml)
![MSRV 1.95](https://img.shields.io/badge/rustc-1.95+-blue.svg)
![MIT](https://img.shields.io/badge/license-MIT-blue.svg)

The only `unsafe` code of the [kafes](https://github.com/etairi/kafes) crates: vector kernels
chosen at run time, each returning what the portable code returns.

- Keccak-f[1600] on several states at once, with AVX2 and AVX-512 on x86-64, and SHAKE128 of
  several messages in lockstep (`Shake128Lanes`).
- The selection of the words of a SHAKE128 block that lie below a bound, with AVX-512F
  (`keep_below`), for the rejection sampling of uniform residues.

`kernels()` reports what the processor has. Setting the environment variable `KAFES_SCALAR`, to
any value, keeps the portable code, which is also what runs on other architectures than x86-64.

Part of [kafes](https://github.com/etairi/kafes), Rust implementations of lattice-based
polynomial commitment schemes. Not audited.

```toml
[dependencies]
kafes-simd = "0.1"
```

[`docs/testing.md`](docs/testing.md) lists what is tested and where the known answers come from.

## License

MIT ([LICENSE](LICENSE)). The crate lists the works it is ported from in its [NOTICE](NOTICE).
